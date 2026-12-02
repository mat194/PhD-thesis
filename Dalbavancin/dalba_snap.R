library(tidyverse)

# Data -----------------------------------------------------------------------

df <- read_delim("Dalbavancin/data/exval_data.csv",
                 delim = ";", trim_ws = TRUE, col_types = cols(.default = "c")) |>
  mutate(across(everything(), ~ na_if(.x, "."))) |>
  type_convert(col_types = cols()) |>
  filter(!is.na(ID)) |>
  arrange(ID, TIME, desc(EVID))

# 1) Remove peak concentrations: samples taken before the end of the infusion
#    of the preceding dose (all peaks are at TIME = dose + 0.5 h; every other
#    sample is > 24 h after the last dose)
df <- df |>
  group_by(ID) |>
  mutate(.last_dose = cummax(if_else(EVID == 1, TIME, -Inf)),
         .last_dur  = DUR[EVID == 1][cumsum(EVID == 1)]) |>
  ungroup() |>
  filter(!(EVID == 0 & TIME - .last_dose <= .last_dur)) |>
  select(-.last_dose, -.last_dur)

# 2) Remove doses given after the last TDM sample; drop patients left without TDM
df <- df |>
  group_by(ID) |>
  filter(any(EVID == 0)) |>
  filter(!(EVID == 1 & TIME > max(TIME[EVID == 0]))) |>
  ungroup()

# Per-patient coverage: model averaging and best model selection ---------------
# For every patient, each PopPK model is fitted (MAP) to all remaining TDM
# samples and the patient's actual doses are simulated forward with no further
# dose. Daily AUC24 is turned into fAUC24/MIC; the first day it falls below the
# target is the day a new dose is needed. Coverage (weeks from the first dose)
# is compared with what the SNAP nomogram claims for the number of doses the
# patient received.

library(data.table); library(writexl); library(posologyr); library(rxode2)
source("Dalbavancin/models.R")

MIC        <- 0.125
PB         <- 0.93            # label protein binding
TARGET     <- 111             # daily fAUC24/MIC
HORIZON_D  <- 140             # days simulated after the first dose

# SNAP claimed duration (weeks) by number of 1500 mg doses; >4 is TDM-guided
snap <- tibble(n_doses = 1:4, snap_lo_wk = c(2, 4, 7, 10), snap_hi_wk = c(3, 5, 8, 12))
snap_windows <- list(c(1, 1), c(8, 15), c(28, 35), c(48, 62))

calculate_bsa_mosteller <- function(weight_kg, height_cm) sqrt((weight_kg * height_cm) / 3600)

df_fit <- df |>
  rename(AMT = DOSE, DV = OUT, eGFR = EGFR) |>
  mutate(AGFR_M = eGFR * calculate_bsa_mosteller(WT, HT) / 1.73)

# Models whose covariates are all in the data (drops the albumin models)
models <- Filter(function(m) all(m$covariates %in% names(df_fit)), Dalbavancin)
names(models)

# Zero-amount dose at the end of the horizon so the MAP profile (which runs to
# the last event + 1 h) covers the whole forward simulation
df_fit <- df_fit |>
  group_by(ID) |>
  group_modify(function(g, key) {
    pad <- g |> slice_max(TIME, n = 1, with_ties = FALSE) |>
      mutate(TIME = HORIZON_D * 24, EVID = 1, AMT = 0, DUR = 0, DV = NA_real_)
    bind_rows(g, pad)
  }) |>
  ungroup() |>
  arrange(ID, TIME, desc(EVID))

fits <- list()
for (i in sort(unique(df_fit$ID))) {
  d_i <- df_fit |> filter(ID == i)
  for (model_name in names(models)) {
    fits[[paste(i, model_name)]] <- tryCatch({
      model <- models[[model_name]]
      map   <- posologyr::poso_estim_map(d_i, model, return_ofv = TRUE, return_model = TRUE, nocb = FALSE)
      prof  <- as_tibble(map$model) |> distinct(time, .keep_all = TRUE) |> arrange(time)
      obs   <- d_i |> filter(EVID == 0)
      pred  <- approx(prof$time, prof$Cc, xout = obs$TIME)$y
      auc_d <- approx(prof$time, prof$AUC, xout = (0:HORIZON_D) * 24, rule = 2)$y
      k     <- nrow(model$omega)
      list(
        crit  = tibble(ID = i, model_name, ofv = map$ofv,
                       ll_exp = -0.5 * map$ofv, aic_exp = -0.5 * map$ofv - k,
                       sse_exp = -0.5 * sum((pred - obs$DV)^2)),
        daily = tibble(ID = i, model_name, day = 1:HORIZON_D, AUC24 = diff(auc_d))
      )
    }, error = function(e) {
      message("Model ", model_name, " failed for ID ", i, ": ", conditionMessage(e)); NULL
    })
  }
}
fits  <- purrr::compact(fits)
crit  <- purrr::map(fits, "crit")  |> list_rbind()
daily <- purrr::map(fits, "daily") |> list_rbind()

# Weights and best model (same three criteria as dalbavancin_analysis.R)
ma_weights <- function(log_w) { w <- exp(log_w - max(log_w)); w / sum(w) }
weights <- crit |>
  group_by(ID) |>
  mutate(LL = ma_weights(ll_exp), AIC = ma_weights(aic_exp), SSE = ma_weights(sse_exp)) |>
  ungroup() |>
  pivot_longer(c(LL, AIC, SSE), names_to = "criterion", values_to = "w")

best <- weights |>
  group_by(ID, criterion) |>
  slice_max(w, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(ID, criterion, best_model = model_name)

daily_sel <- daily |>
  inner_join(weights, by = c("ID", "model_name"), relationship = "many-to-many") |>
  left_join(best, by = c("ID", "criterion")) |>
  group_by(ID, criterion, day, best_model) |>
  summarise(MA   = sum(w * AUC24),
            BEST = AUC24[model_name == best_model], .groups = "drop") |>
  pivot_longer(c(MA, BEST), names_to = "method", values_to = "AUC24") |>
  mutate(fAUC_MIC   = (1 - PB) * AUC24 / MIC,
         best_model = if_else(method == "BEST", best_model, NA_character_),
         method     = paste0(method, "_", criterion))

# Doses received and whether the schedule fits the SNAP nomogram
doses <- df |>
  filter(EVID == 1, DOSE > 0) |>
  group_by(ID) |>
  summarise(n_doses       = n(),
            dose_days     = paste(TIME / 24 + 1, collapse = ", "),
            doses_mg      = paste(DOSE, collapse = ", "),
            last_dose_day = max(TIME) / 24 + 1,
            snap_schedule = n() <= 4 && all(DOSE == 1500) &&
              all(map2_lgl(TIME / 24 + 1, snap_windows[seq_len(min(n(), 4))],
                           function(d, w) d >= w[1] && d <= w[2])),
            .groups = "drop")

coverage <- daily_sel |>
  group_by(ID, method, best_model) |>
  summarise(redose_day = if (any(fAUC_MIC < TARGET)) day[fAUC_MIC < TARGET][1] else NA_real_,
            .groups = "drop") |>
  mutate(covered_wk = (coalesce(redose_day, HORIZON_D + 1) - 1) / 7) |>
  left_join(doses, by = "ID") |>
  left_join(snap, by = "n_doses") |>
  mutate(below_before_last_dose = !is.na(redose_day) & redose_day <= last_dose_day,
         vs_snap = case_when(is.na(snap_lo_wk)        ~ ">4 doses (TDM-guided)",
                             covered_wk < snap_lo_wk  ~ "short of SNAP lower bound",
                             covered_wk < snap_hi_wk  ~ "within SNAP range",
                             TRUE                     ~ "covers SNAP upper bound"))

out_dir <- "Dalbavancin/Concentration/SNAP_patients"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_xlsx(list(coverage = coverage |> arrange(method, ID),
                weights  = weights |> select(ID, criterion, model_name, w) |>
                  pivot_wider(names_from = model_name, values_from = w)),
           file.path(out_dir, "coverage.xlsx"))

print(coverage |> count(method, n_doses, vs_snap) |>
        pivot_wider(names_from = vs_snap, values_from = n, values_fill = 0), n = Inf)

# Plot -------------------------------------------------------------------------
# Coverage per patient (MA and best model, AIC weights) against the SNAP claim.
# Each bar runs from the SNAP claimed duration (upper bound) to the predicted
# coverage: to the right = covered beyond the claim, to the left = redose needed
# before the claim ends. Colour = whether the claim is met.

snap_cols <- c("covers SNAP upper bound"   = "forestgreen",
               "within SNAP range"         = "orange",
               "short of SNAP lower bound" = "red")

plot_cov <- coverage |>
  filter(method %in% c("MA_AIC", "BEST_AIC"), !is.na(snap_hi_wk)) |>
  mutate(method   = factor(method, levels = c("MA_AIC", "BEST_AIC"),
                           labels = c("Model averaging (AIC)", "Best model (AIC)")),
         vs_snap  = factor(vs_snap, levels = names(snap_cols)),
         ID       = fct_reorder(factor(ID), covered_wk - snap_hi_wk, .fun = min)) |>
  group_by(method, n_doses) |>
  mutate(dose_lab = paste0(n_doses, if_else(n_doses == 1, " dose", " doses"),
                           " (SNAP ", snap_lo_wk, "-", snap_hi_wk, " wk)\n",
                           sum(vs_snap == "covers SNAP upper bound"), "/", n(), " covered")) |>
  ungroup()

# Patients who received a non-1500 mg dose: doses shown next to the ID (bold)
id_lab <- plot_cov |>
  distinct(ID, doses_mg) |>
  mutate(other_dose = str_detect(doses_mg, "\\b(?!1500\\b)\\d+"),
         lab = if_else(other_dose, paste0(ID, " (", str_replace_all(doses_mg, ", ", "/"), " mg)"),
                       as.character(ID)))
plot_cov <- plot_cov |> left_join(select(id_lab, ID, other_dose), by = "ID")
id_lab   <- setNames(id_lab$lab, id_lab$ID)

# TDM samples (after filtering) on the same weeks axis; filled = total
# concentration below the target-equivalent concentration at PB/MIC
C_EQ <- TARGET * MIC / (1 - PB) / 24   # 8.26 mg/L
tdm_plot <- df |>
  filter(EVID == 0) |>
  transmute(ID = factor(ID, levels = levels(plot_cov$ID)), tdm_wk = TIME / 24 / 7,
            tdm_below = factor(OUT < C_EQ, levels = c(FALSE, TRUE),
                               labels = c(paste0("TDM ≥ ", round(C_EQ, 1), " mg/L"),
                                          paste0("TDM < ", round(C_EQ, 1), " mg/L")))) |>
  inner_join(distinct(plot_cov, ID, method, dose_lab), by = "ID", relationship = "many-to-many")

p <- ggplot(plot_cov, aes(y = ID)) +
  # drawn on every row (transparent unless highlighted) so the y order stays by coverage
  geom_tile(aes(x = HORIZON_D / 14, alpha = other_dose), width = HORIZON_D / 7 + 1, height = 1,
            fill = "#cfe0f7", show.legend = FALSE) +
  scale_alpha_manual(values = c(`FALSE` = 0, `TRUE` = 1)) +
  geom_tile(aes(x = (snap_lo_wk + snap_hi_wk) / 2, width = snap_hi_wk - snap_lo_wk),
            height = 0.8, fill = "grey85") +
  geom_segment(aes(x = snap_hi_wk, xend = covered_wk, yend = ID, colour = vs_snap), linewidth = 0.8, show.legend = TRUE) +
  geom_point(aes(x = covered_wk, colour = vs_snap), size = 2, show.legend = TRUE) +
  geom_point(data = tdm_plot, aes(x = tdm_wk, fill = tdm_below), shape = 23, size = 1.8, stroke = 0.4) +
  scale_fill_manual(values = c("white", "black"), name = NULL) +
  # unused colour levels need show.legend = TRUE to get a key (orange); keep
  # that from leaking into the alpha and fill legends
  guides(alpha = "none", fill = guide_legend(override.aes = list(linetype = 0))) +
  facet_grid(dose_lab ~ method, scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = id_lab) +
  scale_colour_manual(values = snap_cols, drop = FALSE,
                      labels = c("Covered for the whole SNAP claim",
                                 "Covered for the lower bound only",
                                 "Redose needed before the SNAP claim")) +
  scale_x_continuous(breaks = seq(0, HORIZON_D / 7, 2)) +
  labs(title = "Is each patient covered for the duration the SNAP nomogram claims?",
       subtitle = paste0("Point: weeks from first dose until daily fAUC24/MIC < ", TARGET, " (MIC ", MIC,
                         " mg/L, PB ", PB * 100, " %). Grey: SNAP claimed duration for the doses received.\n",
                         "Bar: margin from the SNAP upper bound (right = covered longer, left = shorter).\n",
                         "Diamond: TDM sample time (black = total concentration below the target-equivalent ",
                         round(C_EQ, 1), " mg/L).\n",
                         "Blue rows: received a dose other than 1500 mg (doses next to the ID)."),
       x = "Covered (weeks)", y = NULL, colour = NULL) +
  theme_minimal() +
  theme(strip.text.y = element_text(angle = 0, face = "bold"), strip.text.x = element_text(face = "bold"),
        panel.grid.minor = element_blank(), legend.position = "bottom", legend.box = "vertical")
ggsave(file.path(out_dir, "coverage.png"), p, width = 12, height = 12, dpi = 150, bg = "white")
