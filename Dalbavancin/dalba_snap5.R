library(tidyverse); library(data.table); library(writexl)
library(posologyr); library(rxode2)

source("Dalbavancin/models.R")

# Dalbavancin duration dosing guide (Table 1): fixed dose days counted from
# blood culture reveal (day 1), no dosing windows. Target as in dalba_snap2.R:
# daily fAUC24/MIC > TARGET on every day up to the claimed duration, for
# MIC 0.125 and 0.25 mg/L (protein binding fixed at the label value).
# As dalba_snap4.R, but with a renal dose reduction: 1125 mg per dose (instead
# of 1500 mg) when renal function is < 30 mL/min. The virtual population has no
# age or serum creatinine, so Cockcroft-Gault CrCl cannot be computed; eGFR is
# used as its surrogate (i.e. the whole "eGFR <30" class gets 1125 mg).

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
TARGET     <- 111             # daily fAUC24/MIC target
MICS       <- c(0.125, 0.25)  # mg/L
PB         <- 0.93            # label protein binding of dalbavancin
AMT        <- 1500            # mg per dose
AMT_RENAL  <- 1125            # mg per dose when renal function < RENAL_CUT
RENAL_CUT  <- 30              # mL/min (eGFR used as CrCl surrogate)
dose_lab   <- paste0(AMT, " mg per dose (", AMT_RENAL, " mg if CrCl < ", RENAL_CUT, ")")

# Duration dosing guide (Table 1). Each dose schedule is checked against the
# estimated minimum effective duration it is used for; the target must hold on
# every day up to that duration.
#   Uncomplicated SAB            : 1 dose (day 1)           -> 2 wk
#   Complicated, source control  : 1-2 doses (day 1, 8)     -> 4 wk
#   Complicated, no source ctrl  : 2-3 doses (day 1, 8, 30) -> 8 wk
# The lower dose counts allowed by footnotes b/c (1 dose for 4 wk, 2 doses for
# 8 wk) are simulated too.
schedules <- list(
  "1 dose"  = list(days = 1,           horizon_wk = c(2, 4)),
  "2 doses" = list(days = c(1, 8),     horizon_wk = c(4, 8)),
  "3 doses" = list(days = c(1, 8, 30), horizon_wk = 8)
)
regimen_levels <- c("1 dose (2 wk)", "1 dose (4 wk)", "2 doses (4 wk)",
                    "2 doses (8 wk)", "3 doses (8 wk)")
nominal <- c("1 dose (2 wk)", "2 doses (4 wk)", "3 doses (8 wk)")   # as in the table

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

# Per-patient event table: one dose per dose day (day 1 = time 0) plus
# observations at every day boundary up to the longest horizon, so the
# cumulative AUC differences give the AUC of each calendar day.
make_events <- function(schedule) {
  horizon_d <- max(schedule$horizon_wk) * 7
  doses <- CJ(id = pop$id, day = schedule$days)[
    data.table(id = pop$id, amt = pop$amt), on = "id"][
    , .(id, time = (day - 1) * 24, amt, dur = 0.5, evid = 1L)]
  obs <- CJ(id = pop$id, time = seq(24, horizon_d * 24, by = 24))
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

# Daily AUC24 (total drug) for every virtual patient; day k = [(k-1)*24, k*24] h
simulate_daily_auc <- function(model, params, schedule) {
  out <- rxode2::rxSolve(model$ppk_model, params = params, events = make_events(schedule),
                         returnType = "data.table")
  out[, id := as.integer(as.character(id))]
  out[order(id, time), .(day = time / 24, AUC24 = AUC - shift(AUC, fill = 0)), by = id]
}

# Lowest daily AUC24 within each horizon (days 1..h*7), one row per patient x horizon
horizon_min <- function(daily, schedule) {
  rbindlist(lapply(schedule$horizon_wk, function(h)
    daily[day <= h * 7, .(min_AUC24 = min(AUC24)), by = id][, horizon_wk := h]))
}

# Per patient x model x schedule x horizon
min_auc <- imap_dfr(models, function(model, model_name) {
  imap_dfr(schedules, function(schedule, sched_name) {
    res <- horizon_min(simulate_daily_auc(model, sample_params(model), schedule), schedule)
    res[, `:=`(model = model_name, regimen = paste0(sched_name, " (", horizon_wk, " wk)"))]
  })
}) |>
  left_join(pop |> select(id, egfr_class, wt_class), by = "id") |>
  mutate(
    egfr_class = factor(egfr_class, levels = egfr_classes$egfr_class),
    wt_class   = factor(wt_class,   levels = bmi_classes$wt_class),
    regimen    = factor(regimen,    levels = regimen_levels),
    model      = factor(model,      levels = names(models))
  )

pta <- min_auc |>
  tidyr::crossing(MIC = MICS) |>
  group_by(MIC, model, regimen, egfr_class, wt_class) |>
  summarise(PTA = 100 * mean((1 - PB) * min_AUC24 / MIC > TARGET), .groups = "drop")

out_dir <- "Dalbavancin/Concentration/PTA_AUC_snap5"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

writexl::write_xlsx(
  split(pta, paste("MIC", pta$MIC)) |>
    map(\(d) d |> select(-MIC) |> pivot_wider(names_from = model, values_from = PTA) |>
          arrange(regimen, egfr_class, wt_class)),
  path = file.path(out_dir, "results.xlsx"))

# Plot -----------------------------------------------------------------------
# One figure per MIC, all models; nominal schedules of the table in bold,
# lower-dose options allowed by footnotes b/c in plain text.

for (mic in MICS) {
  p <- ggplot(filter(pta, MIC == mic), aes(regimen, fct_rev(model), fill = PTA)) +
    geom_tile() +
    geom_text(aes(label = round(PTA)), size = 2.5) +
    facet_grid(wt_class ~ egfr_class) +
    scale_fill_gradientn(colours = c("red", "orange", "yellow", "yellowgreen", "forestgreen"),
                         limits = c(0, 100), name = "PTA (%)") +
    scale_x_discrete(labels = \(x) if_else(x %in% nominal, paste0(x, " *"), x)) +
    labs(title = paste0("Dalbavancin duration dosing guide: MIC ", mic, " mg/L"),
         subtitle = paste0("Daily fAUC24/MIC > ", TARGET, " (PB ", PB * 100, " %, MIC ", mic,
                           " mg/L) every day up to the estimated minimum effective duration (",
                           dose_lab, " on day 1 / 1, 8 / 1, 8, 30 from reveal)\n"),
         x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          panel.grid = element_blank(),
          strip.text = element_text(face = "bold"),
          plot.subtitle = element_text(size = 8))
  ggsave(file.path(out_dir, paste0("PTA_MIC", mic, ".png")), p, width = 12, height = 8, dpi = 150, bg = "white")
}

# fAUC24/MIC over time --------------------------------------------------------
# Daily fAUC24/MIC by eGFR x weight class, percentiles as in Pai 2026 Fig 2.
# Red line: first day the median falls below the target; orange: first day
# fewer than 90% of patients reach it (daily PTA). One plot per MIC, same patients.

prof_dir <- "Dalbavancin/Concentration/Profiles_AUC_snap5"
dir.create(prof_dir, recursive = TRUE, showWarnings = FALSE)
classes <- as.data.table(pop)[, .(id, egfr_class, wt_class)]
first_day <- function(day, cond) if (any(cond)) paste("day", day[cond][1]) else "never"

for (nm in names(models)) for (sc in names(schedules)) {
  schedule  <- schedules[[sc]]
  horizon_d <- max(schedule$horizon_wk) * 7
  daily <- simulate_daily_auc(models[[nm]], sample_params(models[[nm]]), schedule)[classes, on = "id"]
  for (mic in MICS) {
    prof <- daily[, f := (1 - PB) * AUC24 / mic][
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
      geom_vline(xintercept = schedule$horizon_wk * 7, linetype = "dotted", colour = "grey30") +
      geom_vline(data = below[!is.na(pta_day)], aes(xintercept = pta_day), colour = "orange", linetype = "longdash") +
      geom_vline(data = below[!is.na(median_day)], aes(xintercept = median_day), colour = "red") +
      geom_label(data = below, aes(x = Inf, y = Inf, label = label), hjust = 1, vjust = 1,
                 size = 2.5, linewidth = 0, fill = alpha("white", 0.8)) +
      facet_grid(wt_class ~ egfr_class) +
      scale_y_log10() + annotation_logticks(sides = "l") +
      scale_x_continuous(breaks = seq(0, horizon_d, by = 7)) +
      labs(title = paste0(nm, ": ", sc, ", ", dose_lab, " on day ", paste(schedule$days, collapse = ", ")),
           subtitle = paste0("Daily fAUC24/MIC (MIC ", mic, " mg/L, PB ", PB * 100,
                             " %): median, 25-75th and 5-95th percentiles; dashed: target ", TARGET,
                             "; dotted: claimed duration ", paste(schedule$horizon_wk, collapse = "/"), " wk"),
           x = "Day", y = "fAUC24/MIC") +
      theme_minimal() +
      theme(strip.text = element_text(face = "bold"), panel.grid.minor = element_blank())
    ggsave(file.path(prof_dir, paste0(nm, "_", gsub(" ", "", sc), "_MIC", mic, ".png")), p,
           width = 12, height = 8, dpi = 150, bg = "white")
  }
}
