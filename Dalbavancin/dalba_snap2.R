library(tidyverse); library(data.table); library(writexl)
library(posologyr); library(rxode2)

source("Dalbavancin/models.R")

# Keep only models with a renal-function covariate; drop those without covariates
# or with albumin (Carrothers2020, Lodise2026)
renal_covs <- c("AGFR", "AGFR_M", "eGFR", "CLCR")
models <- Filter(function(m) {
  any(m$covariates %in% renal_covs) && !("ALBUMIN" %in% m$covariates)
}, Dalbavancin)
names(models)  # Gregoire2025, Cojutti2022, Pai2026, Sayadi2026

set.seed(123)
rxode2::setRxThreads(2L)

# Settings -----------------------------------------------------------------

N_PER_CELL <- 1000            # virtual patients per eGFR x weight class
MIC        <- 0.125
TARGET     <- 111             # daily fAUC24/MIC target
PB         <- (93:99) / 100   # protein binding 93-99%
# MIC sensitivity (worst-case timing only): PB fixed, MIC on the y axis
MICS       <- c(0.125, 0.25)
PB_MIC     <- 0.93            # label protein binding of dalbavancin

# Dalba-SNAP/Backbone 2.0 nomogram (Appendix I, Table 1, 16 Nov 2026):
# 1500 mg per dose; each later dose falls in a window of days counted from
# eligibility (day 1). Timing scenarios, all with the same patients and random
# effects (differences are due to timing only):
#   random   - one day drawn uniformly from each window per virtual patient
#   earliest - first day of every window (1, 8, 28, 48)
#   latest   - last day of every window (1, 15, 35, 62)
#   worst    - per patient, the lowest exposure over every combination of
#              first/last day in each window (up to 2^3 = 8 combinations)
# Each schedule claims a range of antibiotic duration (weeks); the target must
# hold every day up to the lower bound and, separately, up to the upper bound.
# >4 doses is TDM-guided and not simulated.
AMT <- 1500
regimens <- list(
  "1 dose"  = list(windows = list(c(1, 1)),
                   horizon_wk = c(2, 3)),
  "2 doses" = list(windows = list(c(1, 1), c(8, 15)),
                   horizon_wk = c(4, 5)),
  "3 doses" = list(windows = list(c(1, 1), c(8, 15), c(28, 35)),
                   horizon_wk = c(7, 8)),
  "4 doses" = list(windows = list(c(1, 1), c(8, 15), c(28, 35), c(48, 62)),
                   horizon_wk = c(10, 12))
)
regimen_levels <- unlist(imap(regimens, function(r, nm) paste0(nm, " (", r$horizon_wk, " wk)")))
timings <- c("random", "earliest", "latest", "worst")

# Virtual population ---------------------------------------------------------
# eGFR (CKD-EPI, mL/min/1.73m2) and BMI sampled uniformly within each class;
# absolute GFR / BSA / adjusted BW computed with the same formulas as the app.

egfr_classes <- tribble(
  ~egfr_class,       ~lo, ~hi,
  "eGFR <30",         15,  30,
  "eGFR 30-59",       30,  60,
  "eGFR 60-119",      60, 120,
  "eGFR ≥120",  120, 150
)
bmi_classes <- tribble(
  ~wt_class,        ~bmi_lo, ~bmi_hi,
  "Normal weight",     18.5,      25,
  "Overweight",        25,        30,
  "Obese",             30,        40
)

pop <- tidyr::crossing(egfr_classes, bmi_classes) |>
  slice(rep(seq_len(n()), each = N_PER_CELL)) |>
  mutate(
    id     = row_number(),
    male   = runif(n()) < 0.5,
    HT     = if_else(male, rnorm(n(), 175, 7), rnorm(n(), 162, 7)),
    eGFR   = runif(n(), lo, hi),
    BMI    = runif(n(), bmi_lo, bmi_hi),
    WT     = BMI * (HT / 100)^2,
    BSA    = 0.007184 * WT^0.425 * HT^0.725,       # DuBois
    BSA_M  = sqrt(WT * HT / 3600),                  # Mosteller
    AGFR   = eGFR * BSA / 1.73,
    AGFR_M = eGFR * BSA_M / 1.73,
    IBW    = if_else(male, 50, 45.5) + 2.3 * (HT / 2.54 - 60),
    ABW    = IBW + 0.4 * (WT - IBW)                 # adjusted body weight
  ) |>
  select(-lo, -hi, -bmi_lo, -bmi_hi)

# Simulation -----------------------------------------------------------------

# Per-patient event table: one dose per window (day 1 = time 0) plus daily
# observations up to the longest horizon. days = "random" draws the day
# uniformly within each window; otherwise a vector with one fixed day per window.
make_events <- function(regimen, days) {
  horizon_d <- max(regimen$horizon_wk) * 7
  doses <- rbindlist(lapply(seq_along(regimen$windows), function(j) {
    w <- regimen$windows[[j]]
    day <- if (!identical(days, "random")) days[j]
           else if (w[1] == w[2]) w[1]
           else sample(w[1]:w[2], nrow(pop), replace = TRUE)
    data.table(id = pop$id, time = (day - 1) * 24, amt = AMT, dur = 0.5, evid = 1L)
  }))
  obs <- CJ(id = pop$id, time = seq(0, horizon_d * 24, by = 24))[, evid := 0L]
  rbind(doses, obs, fill = TRUE)[order(id, time, -evid)]
}

# Individual parameters (covariates + random effects); row i = id i
sample_params <- function(model) {
  etas <- MASS::mvrnorm(nrow(pop), rep(0, nrow(model$omega)), model$omega)
  colnames(etas) <- colnames(model$omega)
  bind_cols(pop |> select(any_of(model$covariates)),
            as_tibble(etas),
            as_tibble(as.list(model$theta)))
}

# Daily AUC24 (total drug) for every virtual patient, days 1..max horizon
simulate_daily_auc <- function(model, params, regimen, days) {
  out <- rxode2::rxSolve(model$ppk_model, params = params, events = make_events(regimen, days),
                         returnType = "data.table")
  out[, id := as.integer(as.character(id))]
  out[order(id, time), .(day = time / 24, AUC24 = AUC - shift(AUC, fill = 0)), by = id][day > 0, .(id, day, AUC24)]
}

# Lowest daily AUC24 within each horizon (days 1..h*7), one row per patient x horizon
horizon_min <- function(daily, regimen) {
  rbindlist(lapply(regimen$horizon_wk, function(h)
    daily[day <= h * 7, .(min_AUC24 = min(AUC24)), by = id][, horizon_wk := h]))
}

# Per patient x model x timing x schedule
min_auc <- imap_dfr(models, function(model, model_name) {
  imap_dfr(regimens, function(regimen, regimen_name) {
    params <- sample_params(model)   # shared by all timing scenarios

    # every combination of first/last day in each window
    corners <- expand.grid(lapply(regimen$windows, unique))
    by_corner <- lapply(seq_len(nrow(corners)), function(k)
      horizon_min(simulate_daily_auc(model, params, regimen, unlist(corners[k, ])), regimen))

    res <- rbindlist(list(
      horizon_min(simulate_daily_auc(model, params, regimen, "random"), regimen)[, timing := "random"],
      copy(by_corner[[1]])[, timing := "earliest"],               # first row: all first days
      copy(by_corner[[nrow(corners)]])[, timing := "latest"],     # last row: all last days
      rbindlist(by_corner)[, .(min_AUC24 = min(min_AUC24)), by = .(id, horizon_wk)][, timing := "worst"]
    ), use.names = TRUE)
    res[, `:=`(model = model_name, regimen = paste0(regimen_name, " (", horizon_wk, " wk)"))]
  })
}) |>
  left_join(pop |> select(id, egfr_class, wt_class), by = "id") |>
  mutate(
    timing     = factor(timing,     levels = timings),
    egfr_class = factor(egfr_class, levels = egfr_classes$egfr_class),
    wt_class   = factor(wt_class,   levels = bmi_classes$wt_class),
    regimen    = factor(regimen,    levels = regimen_levels)
  )

# PTA by protein binding (MIC fixed), every timing scenario
pta <- min_auc |>
  tidyr::crossing(PB = PB) |>
  group_by(model, timing, regimen, egfr_class, wt_class, PB) |>
  summarise(PTA = 100 * mean((1 - PB) * min_AUC24 / MIC > TARGET), .groups = "drop") |>
  mutate(PB_lab = factor(paste0(round(PB * 100), " %"), levels = paste0(99:93, " %")))

# PTA by MIC (protein binding fixed), per-patient worst-case timing only
pta_mic <- min_auc |>
  filter(timing == "worst") |>
  tidyr::crossing(MIC = MICS) |>
  group_by(model, regimen, egfr_class, wt_class, MIC) |>
  summarise(PTA = 100 * mean((1 - PB_MIC) * min_AUC24 / MIC > TARGET), .groups = "drop") |>
  mutate(MIC_lab = factor(paste(MIC, "mg/L"), levels = paste(rev(MICS), "mg/L")))

out_dir <- "Dalbavancin/Concentration/PTA"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

writexl::write_xlsx(pta |> select(model, timing, regimen, egfr_class, wt_class, PB, PTA) |>
        pivot_wider(names_from = PB, values_from = PTA) |>
        arrange(model, timing, regimen, egfr_class, wt_class),
        path = file.path(out_dir, "results.xlsx"))

writexl::write_xlsx(pta_mic |> select(model, regimen, egfr_class, wt_class, MIC, PTA) |>
        pivot_wider(names_from = MIC, names_prefix = "MIC ", values_from = PTA) |>
        arrange(model, regimen, egfr_class, wt_class),
        path = file.path(out_dir, "results_MIC_worst.xlsx"))

# Plot -----------------------------------------------------------------------

timing_lab <- c(random   = "1500 mg on day 1, 8-15, 28-35, 48-62 (day drawn uniformly within each window)",
                earliest = "1500 mg on day 1, 8, 28, 48 (first day of each window)",
                latest   = "1500 mg on day 1, 15, 35, 62 (last day of each window)",
                worst    = "Worst case: per patient, lowest exposure over every first/last-day combination of the windows")

pta_heatmap <- function(d, model_name, timing) {
  ggplot(d, aes(regimen, PB_lab, fill = PTA)) +
    geom_tile() +
    facet_grid(wt_class ~ egfr_class, switch = NULL) +
    scale_fill_gradientn(colours = c("red", "orange", "yellow", "yellowgreen", "forestgreen"),
                         limits = c(0, 100), name = "PTA (%)") +
    labs(title = model_name,
         subtitle = paste0("fAUC24/MIC > ", TARGET, " (MIC ", MIC, " mg/L) every day up to the lower / upper claimed duration\n",
                           timing_lab[[timing]]),
         x = NULL, y = "Protein binding") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          panel.grid = element_blank(),
          strip.text = element_text(face = "bold"))
}

for (nm in names(models)) for (tm in timings) {
  p <- pta_heatmap(filter(pta, model == nm, timing == tm), nm, tm)
  file <- if (tm == "random") paste0(nm, ".png") else paste0(nm, "_", tm, ".png")
  ggsave(file.path(out_dir, file), p, width = 12, height = 8, dpi = 150, bg = "white")
}

# Worst-case timing, MIC on the y axis
for (nm in names(models)) {
  p <- pta_heatmap(filter(pta_mic, model == nm), nm, "worst") +
    aes(regimen, MIC_lab) +
    labs(subtitle = paste0("fAUC24/MIC > ", TARGET, " (protein binding ", PB_MIC * 100,
                           " %) every day up to the lower / upper claimed duration\n",
                           timing_lab[["worst"]]),
         y = "MIC")
  ggsave(file.path(out_dir, paste0(nm, "_worst_MIC.png")), p, width = 12, height = 6, dpi = 150, bg = "white")
}

# fAUC24/MIC over time --------------------------------------------------------
# Daily fAUC24/MIC (PB_MIC, MIC) by eGFR x weight class, percentiles
#  Every patient is dosed on the same days: earliest (first day of
# each window) or latest (last day). Red line: first day the median falls below
# the target; orange: first day fewer than 90% of patients reach it (daily PTA).

prof_dir <- "Dalbavancin/Concentration/Profiles"
dir.create(prof_dir, recursive = TRUE, showWarnings = FALSE)
fixed_days <- list(earliest = function(w) w[1], latest = function(w) w[2])
classes <- as.data.table(pop)[, .(id, egfr_class, wt_class)]
first_day <- function(day, cond) if (any(cond)) paste("day", day[cond][1]) else "never"

for (nm in names(models)) for (rg in names(regimens)) {
  regimen <- regimens[[rg]]
  params  <- sample_params(models[[nm]])   # shared by both schedules
  horizon_d <- max(regimen$horizon_wk) * 7
  for (tm in names(fixed_days)) {
    days <- vapply(regimen$windows, fixed_days[[tm]], numeric(1))
    prof <- simulate_daily_auc(models[[nm]], params, regimen, days)[classes, on = "id"][
      , f := (1 - PB_MIC) * AUC24 / MIC][
      , .(p05 = quantile(f, 0.05), p25 = quantile(f, 0.25), p50 = median(f),
          p75 = quantile(f, 0.75), p95 = quantile(f, 0.95), pta = mean(f > TARGET)),
        by = .(egfr_class, wt_class, day)][
      , `:=`(egfr_class = factor(egfr_class, levels = egfr_classes$egfr_class),
             wt_class   = factor(wt_class,   levels = bmi_classes$wt_class))]
    below <- prof[order(day), .(median_day = day[p50 < TARGET][1], pta_day = day[pta < 0.9][1],
                                label = paste0("median < target: ", first_day(day, p50 < TARGET),
                                               "\nPTA < 90%: ", first_day(day, pta < 0.9))),
                  by = .(egfr_class, wt_class)]

    p <- ggplot(prof, aes(day)) +
      geom_ribbon(aes(ymin = p05, ymax = p95), fill = "grey85") +
      geom_ribbon(aes(ymin = p25, ymax = p75), fill = "grey60") +
      geom_line(aes(y = p50), linewidth = 0.6) +
      geom_hline(yintercept = TARGET, linetype = "dashed") +
      geom_vline(xintercept = regimen$horizon_wk * 7, linetype = "dotted", colour = "grey30") +
      geom_vline(data = below[!is.na(pta_day)], aes(xintercept = pta_day), colour = "orange", linetype = "longdash") +
      geom_vline(data = below[!is.na(median_day)], aes(xintercept = median_day), colour = "red") +
      geom_label(data = below, aes(x = Inf, y = Inf, label = label), hjust = 1, vjust = 1,
                 size = 2.5, linewidth = 0, fill = alpha("white", 0.8)) +
      facet_grid(wt_class ~ egfr_class) +
      scale_y_log10() + annotation_logticks(sides = "l") +
      scale_x_continuous(breaks = seq(0, horizon_d, by = 7)) +
      labs(title = paste0(nm, ": ", rg, ", ", AMT, " mg on day ", paste(days, collapse = ", ")),
           subtitle = paste0("Daily fAUC24/MIC (MIC ", MIC, " mg/L, PB ", PB_MIC * 100,
                             " %): median, 25-75th and 5-95th percentiles; dashed: target ", TARGET,
                             "; dotted: claimed duration ", paste(regimen$horizon_wk, collapse = "/"), " wk"),
           x = "Day", y = "fAUC24/MIC") +
      theme_minimal() +
      theme(strip.text = element_text(face = "bold"), panel.grid.minor = element_blank())
    ggsave(file.path(prof_dir, paste0(nm, "_", gsub(" ", "", rg), "_", tm, ".png")), p,
           width = 12, height = 8, dpi = 150, bg = "white")
  }
}
