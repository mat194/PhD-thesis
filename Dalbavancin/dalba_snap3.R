library(tidyverse); library(data.table); library(writexl)
library(posologyr); library(rxode2)

source("Dalbavancin/models.R")

# Same simulation as dalba_snap2.R, but the target is a total (bound + unbound)
# plasma concentration >= C_TARGET at every time up to the claimed duration,
# so no protein binding or MIC assumption is needed.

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
C_TARGET   <- 16              # total concentration target (mg/L)
# Second target (as in dalba_snap2.R): daily fAUC24/MIC > AUC_TARGET every day
AUC_TARGET <- 111
MIC        <- 0.25            # mg/L
PB         <- 0.93            # label protein binding of dalbavancin

# Dalba-SNAP/Backbone 2.0 nomogram (Appendix I, Table 1, 16 Nov 2026):
# 1500 mg per dose; each later dose falls in a window of days counted from
# eligibility (day 1). Timing scenarios, all with the same patients and random
# effects (differences are due to timing only):
#   random   - one day drawn uniformly from each window per virtual patient
#   earliest - first day of every window (1, 8, 28, 48)
#   latest   - last day of every window (1, 15, 35, 62)
# Each schedule claims a range of antibiotic duration (weeks); the target must
# hold at all times up to the lower bound and, separately, up to the upper bound.
# >4 doses is TDM-guided and not simulated.
AMT <- 1500
# Renal dose reduction: 1125 mg per dose when renal function < 30 mL/min. The
# virtual population has no age or serum creatinine, so Cockcroft-Gault CrCl
# cannot be computed; eGFR is used as its surrogate (the "eGFR <30" class).
AMT_RENAL <- 1125
RENAL_CUT <- 30
dose_lab  <- paste0(AMT, " mg per dose (", AMT_RENAL, " mg if CrCl < ", RENAL_CUT, ")")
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
timings <- c("random", "earliest", "latest")

# Virtual population ---------------------------------------------------------
# eGFR (CKD-EPI, mL/min/1.73m2) and BMI sampled uniformly within each class;
# absolute GFR / BSA / adjusted BW computed with the same formulas as the app.

egfr_classes <- tribble(
  ~egfr_class,       ~lo, ~hi,
  "eGFR <30",         15,  29.9,
  "eGFR 30-59",       30,  59.9,
  "eGFR 60-119",      60, 120,
  "eGFR ≥120",  120, 150
)
bmi_classes <- tribble(
  ~wt_class,        ~bmi_lo, ~bmi_hi,
  "Normal weight",     18.5,      24.9,
  "Overweight",        25,        29.9,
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
    ABW    = IBW + 0.4 * (WT - IBW),                # adjusted body weight
    amt    = if_else(eGFR < RENAL_CUT, AMT_RENAL, AMT)   # mg per dose
  ) |>
  select(-lo, -hi, -bmi_lo, -bmi_hi)

# Simulation -----------------------------------------------------------------

# Per-patient event table: one dose per window (day 1 = time 0) plus daily
# observations up to the longest horizon. Doses start at day boundaries, so the
# daily observations fall on the troughs (the concentration is still pre-dose at
# the start of the infusion) and the daily minimum is the true minimum.
# days = "random" draws the day uniformly within each window; otherwise a vector
# with one fixed day per window. peaks = TRUE adds an observation at the end of
# each infusion (for plotting only).
make_events <- function(regimen, days, peaks = FALSE) {
  horizon_d <- max(regimen$horizon_wk) * 7
  doses <- rbindlist(lapply(seq_along(regimen$windows), function(j) {
    w <- regimen$windows[[j]]
    day <- if (!identical(days, "random")) days[j]
           else if (w[1] == w[2]) w[1]
           else sample(w[1]:w[2], nrow(pop), replace = TRUE)
    data.table(id = pop$id, time = (day - 1) * 24, amt = pop$amt, dur = 0.5, evid = 1L)
  }))
  obs <- CJ(id = pop$id, time = seq(24, horizon_d * 24, by = 24))
  if (peaks) obs <- unique(rbind(obs, doses[, .(id, time = time + 0.5)]))
  rbind(doses, obs[, evid := 0L], fill = TRUE)[order(id, time, -evid)]
}

# Individual parameters (covariates + random effects); row i = id i
sample_params <- function(model) {
  etas <- MASS::mvrnorm(nrow(pop), rep(0, nrow(model$omega)), model$omega)
  colnames(etas) <- colnames(model$omega)
  bind_cols(pop |> select(any_of(model$covariates)),
            as_tibble(etas),
            as_tibble(as.list(model$theta)))
}

# Total plasma concentration for every virtual patient (time in days)
simulate_conc <- function(model, params, regimen, days, peaks = FALSE) {
  out <- rxode2::rxSolve(model$ppk_model, params = params, events = make_events(regimen, days, peaks),
                         returnType = "data.table")
  out[, id := as.integer(as.character(id))]
  out[, .(id, day = time / 24, C = Cc, AUC)]
}

# Lowest concentration and lowest daily AUC24 within each horizon (time <= h
# weeks), one row per patient x horizon. Observations are at day boundaries only
# (peaks = FALSE), so consecutive AUC differences are the AUC of each day.
horizon_min <- function(conc, regimen) {
  conc <- conc[order(id, day)][, AUC24 := AUC - shift(AUC, fill = 0), by = id]
  rbindlist(lapply(regimen$horizon_wk, function(h)
    conc[day <= h * 7, .(min_C = min(C), min_AUC24 = min(AUC24[day > 0])), by = id][, horizon_wk := h]))
}

# Per patient x model x timing x schedule
min_conc <- imap_dfr(models, function(model, model_name) {
  imap_dfr(regimens, function(regimen, regimen_name) {
    params <- sample_params(model)   # shared by all timing scenarios

    sched <- list(random   = "random",
                  earliest = vapply(regimen$windows, function(w) w[1], numeric(1)),
                  latest   = vapply(regimen$windows, function(w) w[2], numeric(1)))
    res <- rbindlist(imap(sched, function(days, tm)
      horizon_min(simulate_conc(model, params, regimen, days), regimen)[, timing := tm]))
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

# One PTA table per target; each goes to its own folder with the same plots
targets <- list(
  PTA_C16 = list(
    pass  = quote(min_C >= C_TARGET),
    label = paste0("Total concentration ≥ ", C_TARGET, " mg/L at all times")),
  PTA_AUC_MIC0.25 = list(
    pass  = quote((1 - PB) * min_AUC24 / MIC > AUC_TARGET),
    label = paste0("Daily fAUC24/MIC > ", AUC_TARGET, " (PB ", PB * 100, " %, MIC ", MIC, " mg/L) every day"))
)

# Plot -----------------------------------------------------------------------

timing_lab <- c(random   = "Random: day drawn uniformly within each window (1, 8-15, 28-35, 48-62)",
                earliest = "Earliest: day 1, 8, 28, 48",
                latest   = "Latest: day 1, 15, 35, 62")

for (tg in names(targets)) {
pta <- min_conc |>
  group_by(model, timing, regimen, egfr_class, wt_class) |>
  summarise(PTA = 100 * mean(!!targets[[tg]]$pass), .groups = "drop")

out_dir <- file.path("Dalbavancin/Concentration", tg)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

writexl::write_xlsx(pta |> pivot_wider(names_from = timing, values_from = PTA) |>
        arrange(model, regimen, egfr_class, wt_class),
        path = file.path(out_dir, "results.xlsx"))

for (nm in names(models)) {
  p <- ggplot(filter(pta, model == nm), aes(regimen, fct_rev(timing), fill = PTA)) +
    geom_tile() +
    geom_text(aes(label = round(PTA)), size = 2.5) +
    facet_grid(wt_class ~ egfr_class) +
    scale_fill_gradientn(colours = c("red", "orange", "yellow", "yellowgreen", "forestgreen"),
                         limits = c(0, 100), name = "PTA (%)") +
    labs(title = nm,
         subtitle = paste0(targets[[tg]]$label, " up to the lower / upper claimed duration (",
                           dose_lab, ")\n", paste(timing_lab, collapse = "; ")),
         x = NULL, y = "Dosing day within windows") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          panel.grid = element_blank(),
          strip.text = element_text(face = "bold"),
          plot.subtitle = element_text(size = 8))
  ggsave(file.path(out_dir, paste0(nm, ".png")), p, width = 12, height = 8, dpi = 150, bg = "white")
}
}

# Concentration over time -----------------------------------------------------
# Total concentration by eGFR x weight class, percentiles as in Pai 2026 Fig 2.
# Every patient is dosed on the same days: earliest (first day of each window)
# or latest (last day). Concentrations at day boundaries (troughs) plus the end
# of each infusion (peaks). Red line: first time the median falls below the
# target; orange: first time fewer than 90% of patients are above it.
# x axis in calendar days (day 1 = first dose at time 0).

prof_dir <- "Dalbavancin/Concentration/Profiles_C16"
dir.create(prof_dir, recursive = TRUE, showWarnings = FALSE)
fixed_days <- list(earliest = function(w) w[1], latest = function(w) w[2])
classes <- as.data.table(pop)[, .(id, egfr_class, wt_class)]
first_day <- function(day, cond) if (any(cond)) paste("day", floor(day[cond][1])) else "never"

for (nm in names(models)) for (rg in names(regimens)) {
  regimen <- regimens[[rg]]
  params  <- sample_params(models[[nm]])   # shared by both schedules
  horizon_d <- max(regimen$horizon_wk) * 7
  for (tm in names(fixed_days)) {
    days <- vapply(regimen$windows, fixed_days[[tm]], numeric(1))
    prof <- simulate_conc(models[[nm]], params, regimen, days, peaks = TRUE)[, day := day + 1][classes, on = "id"][
      , .(p05 = quantile(C, 0.05), p25 = quantile(C, 0.25), p50 = median(C),
          p75 = quantile(C, 0.75), p95 = quantile(C, 0.95), pta = mean(C >= C_TARGET)),
        by = .(egfr_class, wt_class, day)][
      , `:=`(egfr_class = factor(egfr_class, levels = egfr_classes$egfr_class),
             wt_class   = factor(wt_class,   levels = bmi_classes$wt_class))]
    below <- prof[order(day), .(median_day = day[p50 < C_TARGET][1], pta_day = day[pta < 0.9][1],
                                label = paste0("median < target: ", first_day(day, p50 < C_TARGET),
                                               "\nPTA < 90%: ", first_day(day, pta < 0.9))),
                  by = .(egfr_class, wt_class)]

    p <- ggplot(prof, aes(day)) +
      geom_ribbon(aes(ymin = p05, ymax = p95), fill = "grey85") +
      geom_ribbon(aes(ymin = p25, ymax = p75), fill = "grey60") +
      geom_line(aes(y = p50), linewidth = 0.6) +
      geom_hline(yintercept = C_TARGET, linetype = "dashed") +
      geom_vline(xintercept = regimen$horizon_wk * 7 + 1, linetype = "dotted", colour = "grey30") +
      geom_vline(data = below[!is.na(pta_day)], aes(xintercept = pta_day), colour = "orange", linetype = "longdash") +
      geom_vline(data = below[!is.na(median_day)], aes(xintercept = median_day), colour = "red") +
      geom_label(data = below, aes(x = Inf, y = Inf, label = label), hjust = 1, vjust = 1,
                 size = 2.5, linewidth = 0, fill = alpha("white", 0.8)) +
      facet_grid(wt_class ~ egfr_class) +
      scale_y_log10() + annotation_logticks(sides = "l") +
      scale_x_continuous(breaks = seq(1, horizon_d + 1, by = 7)) +
      labs(title = paste0(nm, ": ", rg, ", ", dose_lab, " on day ", paste(days, collapse = ", "),
                          " (", tm, " day of each window)"),
           subtitle = paste0("Total concentration: median, 25-75th and 5-95th percentiles; dashed: target ",
                             C_TARGET, " mg/L; dotted: claimed duration ",
                             paste(regimen$horizon_wk, collapse = "/"), " wk"),
           x = "Day", y = "Dalbavancin concentration (mg/L)") +
      theme_minimal() +
      theme(strip.text = element_text(face = "bold"), panel.grid.minor = element_blank())
    ggsave(file.path(prof_dir, paste0(nm, "_", gsub(" ", "", rg), "_", tm, ".png")), p,
           width = 12, height = 8, dpi = 150, bg = "white")
  }
}
