library(tidyverse);library(data.table);library(ggrepel)
library(npde);library(vpc)

source("~/PhD-thesis/Utils/Functions.R")
source("~/PhD-thesis/Utils/med.R")
source("~/PhD-thesis/Dalbavancin/models.R")
set.seed(456)

models_dalbavancin <- Dalbavancin

calculate_bsa_mosteller <- function(weight_kg, height_cm) sqrt((weight_kg * height_cm) / 3600)

# no creatinine in exval_data.csv: back out an implied SCr from EGFR (CKD-EPI)
# so CLCR (Cockcroft-Gault) can be computed
scr_from_egfr <- function(age, egfr, gender) {
  if (anyNA(c(age, egfr, gender))) return(NA_real_)
  f <- function(scr) calculate_egfr_safe(age, scr, gender) - egfr
  tryCatch(uniroot(f, interval = c(0.1, 20))$root, error = function(e) NA_real_)
}

# data --------------------------------------------------------------------

df <- read_delim("Dalbavancin/data/exval_data.csv",
                  delim = ";", escape_double = FALSE, trim_ws = TRUE,
                  col_types = cols(.default = "c")) |>
  mutate(across(everything(), ~ na_if(.x, "."))) |>
  readr::type_convert() |>
  filter_out(is.na(ID)) |>
  rename(AMT = DOSE, DV = OUT, eGFR = EGFR) |>
  mutate(gender = if_else(SEX == 0, "female", "male", missing = NA_character_)) |>
  rowwise() |>
  mutate(
    AGFR_M = eGFR * calculate_bsa_mosteller(WT, HT) / 1.73,
    .SCR_implied = scr_from_egfr(AGE, eGFR, gender),
    CLCR = calculate_crcl_safe(age = AGE, weight_kg = WT,
                               serum_creatinine_mg_dl = .SCR_implied, gender = gender)
  ) |>
  ungroup() |>
  select(-.SCR_implied)

# Fix last dose -----------------------------------------------------------

.n_before <- nrow(df)

df <- df %>%
  group_by(ID) %>%
  group_modify(function(g, key) {
    last_tdm <- suppressWarnings(max(g$TIME[g$EVID == 0 & !is.na(g$DV)]))
    if (!is.finite(last_tdm)) return(g)
    pad <- g |>
      slice_max(TIME, n = 1, with_ties = FALSE) |>
      mutate(TIME = last_tdm + 1, EVID = 1, AMT = 0, DUR = 0, DV = NA_real_)
    bind_rows(g, pad) |> arrange(TIME)
  }) %>%
  ungroup()

message("Righe segnaposto aggiunte: ", nrow(df) - .n_before)

# Mask events -------------------------------------------------------------

mask_tdm_after <- function(data, n_keep) {
  data |>
    arrange(ID, TIME) |>
    group_by(ID) |>
    mutate(
      .tdm_i = cumsum(EVID == 0 & !is.na(DV)),
      EVID   = replace(EVID, EVID == 0 & !is.na(DV) & .tdm_i > n_keep, 2)
    ) |>
    filter(any(EVID == 0 & !is.na(DV)) & any(EVID == 2)) |>
    ungroup()
}

df_tdm1 <- mask_tdm_after(df, 1) |> filter_out(.tdm_i >= 3)

# Population evaluation ---------------------------------------------------

# Same patients and same target as the MAP loop: drop the 1st TDM (the one
# MAP fits) and turn the masked 2nd TDM back into an observation, so the
# population prediction is scored on the 2nd concentration only. Unmasking
# leaks nothing: the population prediction never looks at DV.
population_df <- df_tdm1 |>
  filter_out(EVID == 0 & !is.na(DV)) |>
  mutate(EVID = replace(EVID, EVID == 2, 0))
pop_n_simul   <- 1000
pop_pred_stat <- "typical"
pop_grid_n    <- 400

results <- list()

for (i in sort(unique(population_df$ID))) {
  message("Processing item ", i, " of ", length(unique(population_df$ID)))

  df_i <- population_df |> filter(ID == i)
  max_time_i <- max(df_i$TIME, na.rm = TRUE)

  by_i <- if (pop_n_simul > 0) max(0.1, max_time_i / pop_grid_n) else 0.1
  et_i <- rxode2::as.et(df_i)
  et_i$add.sampling(seq(0, max_time_i, by = by_i))

  obs_i <- df_i |> filter(EVID == 0, !is.na(DV)) |> select(TIME, DV)

  id_key <- as.character(i)
  results[[id_key]] <- list()

  for (model_name in names(models_dalbavancin)) {
    message("Testing model ", model_name, " for ID ", i)

    result_i <- tryCatch({
      model <- models_dalbavancin[[model_name]]

      solve_pop <- function(K) {
        s <- posologyr::poso_simu_pop(df_i, model, n_simul = K)
        s$model <- posologyr::poso_replace_et(
          target_model = s$model,
          prior_model  = model,
          event_table  = et_i
        )
        as.data.frame(s$model)
      }

      pred_i <- solve_pop(0) |>
        select(time, Cc_typical = Cc, AUC_typical = AUC) |>
        distinct(time, .keep_all = TRUE) |>
        arrange(time)

      if (pop_n_simul > 0) {
        sim_raw <- solve_pop(pop_n_simul)
        if (!"sim.id" %in% names(sim_raw)) sim_raw$sim.id <- 1L

        pred_i <- sim_raw |>
          select(sim.id, time, Cc, AUC) |>
          distinct(sim.id, time, .keep_all = TRUE) |>
          group_by(time) |>
          summarise(
            Cc_median  = median(Cc),
            Cc_mean    = mean(Cc),
            Cc_p05     = unname(quantile(Cc, 0.05)),
            Cc_p95     = unname(quantile(Cc, 0.95)),
            AUC_median = median(AUC),
            AUC_mean   = mean(AUC),
            .groups    = "drop"
          ) |>
          right_join(pred_i, by = "time") |>
          arrange(time)
      }

      pred_i |>
        mutate(
          Cc  = .data[[paste0("Cc_",  pop_pred_stat)]],
          AUC = .data[[paste0("AUC_", pop_pred_stat)]],
          ID  = i
        ) |>
        left_join(obs_i, by = c("time" = "TIME"))

    }, error = function(e) {
      message("  Model ", model_name, " failed for ID ", i, ": ", conditionMessage(e))
      NULL
    })

    results[[id_key]][[model_name]] <- result_i
  }
}

combined_results <- list()
for (model_name in names(models_dalbavancin)) {
  combined_model_data <- do.call(rbind, lapply(results, `[[`, model_name))
  combined_results[[model_name]] <- combined_model_data
}

results_metrics <- lapply(combined_results, function(model_data) {
  model_data <- model_data %>% rename(predicted = Cc, observed = DV)
  model_data <- model_data %>% filter(!is.na(predicted) & !is.na(observed))
  calculate_metrics(model_data, n_bootstrap = 10000, conf_level = 0.95,
                    id_col = "ID")
})

results_df <- bind_rows(
  lapply(names(results_metrics), function(model_name) {
    metrics <- results_metrics[[model_name]]

    data.frame(
      Model = model_name,
      Bias = metrics$Bias,
      Bias_Lower_CI = metrics[["Bias_CI"]][["lower"]],
      Bias_Upper_CI = metrics[["Bias_CI"]][["upper"]],
      rBias = metrics$rBias,
      rBias_Lower_CI = metrics[["rBias_CI"]][["lower"]],
      rBias_Upper_CI = metrics[["rBias_CI"]][["upper"]],
      rRMSE = metrics$rRMSE,
      rRMSE_Lower_CI = metrics[["rRMSE_CI"]][["lower"]],
      rRMSE_Upper_CI = metrics[["rRMSE_CI"]][["upper"]],
      MDPE = metrics$MDPE,
      MDPE_Lower_CI = metrics[["MDPE_CI"]][["lower"]],
      MDPE_Upper_CI = metrics[["MDPE_CI"]][["upper"]],
      MDAPE = metrics$MDAPE,
      MDAPE_Lower_CI = metrics[["MDAPE_CI"]][["lower"]],
      MDAPE_Upper_CI = metrics[["MDAPE_CI"]][["upper"]],
      F20 = metrics$F20,
      F20_Lower_CI = metrics[["F20_CI"]][["lower"]],
      F20_Upper_CI = metrics[["F20_CI"]][["upper"]],
      F30 = metrics$F30,
      F30_Lower_CI = metrics[["F30_CI"]][["lower"]],
      F30_Upper_CI = metrics[["F30_CI"]][["upper"]]
    )
  })
)

rownames(results_df) <- NULL

results_df <- results_df |>
  mutate(across(Bias:F30_Upper_CI, ~ round(., 2)))

# Population metric plots -------------------------------------------------

results_df <- results_df |>
  mutate(bias_ok = abs(rBias) <= 20 & rBias_Lower_CI <= 0 & rBias_Upper_CI >= 0)

theme_metrics <- theme_classic(base_size = 15) +
  theme(
    plot.title    = element_text(size = 17, face = "bold"),
    plot.subtitle = element_text(size = 12, colour = "grey30"),
    axis.text     = element_text(size = 13),
    axis.title    = element_text(size = 14),
    legend.position = "top",
    panel.grid.major.x = element_line(colour = "grey92")
  )

pass_cols <- c(`TRUE` = "#1b7837", `FALSE` = "#b2182b")

bias_levels <- results_df |> arrange(abs(rBias)) |> pull(Model)

plot_rBias <- ggplot(results_df |> mutate(Model = factor(Model, levels = bias_levels)), aes(x = Model, y = rBias)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -20, ymax = 20,
           fill = "grey60", alpha = 0.18) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey20") +
  geom_errorbar(aes(ymin = rBias_Lower_CI, ymax = rBias_Upper_CI, colour = bias_ok),
                width = 0.25, linewidth = 0.7) +
  geom_point(aes(colour = bias_ok), size = 3.2) +
  geom_text(aes(y = rBias_Upper_CI, label = sprintf("%+.1f", rBias)),
            hjust = -0.4, size = 4, colour = "grey20") +
  scale_colour_manual(
    values = pass_cols, breaks = c("TRUE", "FALSE"),
    labels = c("meets criterion", "fails criterion"), name = NULL, drop = FALSE
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.20))) +
  coord_flip() +
  labs(title = "Bias: relative prediction error", x = NULL, y = "rBias (%)") +
  theme_metrics

rrmse_levels <- results_df |> arrange(rRMSE) |> pull(Model)

plot_rRMSE <- ggplot(results_df |> mutate(Model = factor(Model, levels = rrmse_levels)), aes(x = Model, y = rRMSE)) +
  geom_col(fill = "#4575b4", width = 0.7, alpha = 0.8) +
  geom_point(aes(y = rRMSE)) +
  geom_errorbar(aes(ymin = rRMSE_Lower_CI, ymax = rRMSE_Upper_CI),
                width = 0.25, linewidth = 0.6, colour = "grey20") +
  geom_text(aes(y = rRMSE_Upper_CI, label = sprintf("%.1f", rRMSE)),
            hjust = -0.3, size = 4, colour = "grey20") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
  coord_flip() +
  labs(title = "Precision: relative RMSE", x = NULL, y = "rRMSE (%)") +
  theme_metrics

mdape_levels <- results_df |> arrange(MDAPE) |> pull(Model)

plot_MDAPE <- ggplot(results_df |> mutate(Model = factor(Model, levels = mdape_levels)), aes(x = Model, y = MDAPE)) +
  geom_col(fill = "#4575b4", width = 0.7, alpha = 0.8) +
  geom_point() +
  geom_errorbar(aes(ymin = MDAPE_Lower_CI, ymax = MDAPE_Upper_CI),
                width = 0.25, linewidth = 0.6, colour = "grey20") +
  geom_text(aes(y = MDAPE_Upper_CI, label = sprintf("%.1f", MDAPE)),
            hjust = -0.3, size = 4, colour = "grey20") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
  coord_flip() +
  labs(title = "Precision: median absolute relative prediction error", x = NULL, y = "MDAPE (%)") +
  theme_metrics

f_levels <- results_df |> mutate(.rank = (F20 + F30) / 2) |> arrange(.rank) |> pull(Model)

f_df <- results_df |>
  transmute(
    Model,
    F20_est = F20, F20_lo = F20_Lower_CI, F20_hi = F20_Upper_CI,
    F30_est = F30, F30_lo = F30_Lower_CI, F30_hi = F30_Upper_CI
  ) %>%
  mutate(Model = factor(Model, levels = f_levels)) %>%
  pivot_longer(cols = -Model, names_to = c("Band", ".value"), names_sep = "_")

plot_F <- ggplot(f_df, aes(x = Model, y = est, fill = Band)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_point(aes(y = est), position = position_dodge(width = 0.75), show.legend = FALSE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.75),
                width = 0.25, linewidth = 0.6, colour = "grey20") +
  geom_text(aes(y = hi, label = sprintf("%.0f", est)),
            position = position_dodge(width = 0.75), hjust = -0.3, size = 3.5, colour = "grey20") +
  scale_fill_manual(
    values = c(F20 = "#a6bddb", F30 = "#2b8cbe"),
    labels = c(F20 = "within +/-20%", F30 = "within +/-30%"), name = NULL
  ) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.12))) +
  coord_flip() +
  labs(title = "Accuracy: samples predicted within +/-20% and +/-30%", x = NULL, y = "Samples (%)") +
  theme_metrics

combined_results_tot <- bind_rows(combined_results, .id = "model")

plot_ipred <- ggplot(combined_results_tot |> filter_out(is.na(DV)), aes(x = DV, y = Cc)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
  geom_text_repel(aes(label = ID), size = 3, max.overlaps = 10) +
  labs(title = "Model Fit", x = "Observed", y = "Predicted") +
  theme_classic() +
  coord_fixed() +
  facet_wrap(~model)

obs_df <- df %>%
  filter(EVID %in% c(0), !is.na(DV)) %>%
  transmute(ID, TIME, OBSERVED = DV) %>%
  distinct()

dir.create("Dalbavancin/Concentration/POP", recursive = TRUE, showWarnings = FALSE)

for (i in sort(unique(combined_results_tot$ID))) {
  ggplot(combined_results_tot |> filter(ID == i), aes(x = time, y = Cc, group = ID)) +
    geom_line() +
    geom_point(data = obs_df |> filter(ID == i), aes(x = TIME, y = OBSERVED, group = ID),
               size = 1, colour = "brown", na.rm = TRUE) +
    theme_minimal() +
    facet_wrap(~ model, scales = "free")

  ggsave(paste0("Dalbavancin/Concentration/POP/", i, ".png"))
}

# NPDE and VPC evaluation (population, a priori model) --------------------

npde_vpc_n_sim <- pop_n_simul

npde_results <- list()
vpc_plots    <- list()

for (model_name in names(models_dalbavancin)) {
  message("NPDE/VPC: simulating model ", model_name)
  model <- models_dalbavancin[[model_name]]

  obs_rows <- list()
  sim_rows <- list()

  for (i in sort(unique(population_df$ID))) {
    dat_i <- population_df |> filter(ID == i)

    sim_i <- tryCatch(
      med_simulate_patient(dat_i, model, K = npde_vpc_n_sim, nonneg = "none"),
      error = function(e) {
        message("  ID ", i, " failed: ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(sim_i)) next

    times_i <- attr(sim_i, "times")
    obs_rows[[as.character(i)]] <- tibble(ID = i, TIME = times_i, DV = attr(sim_i, "y_obs"))
    sim_rows[[as.character(i)]] <- tibble(
      ID   = i,
      irep = rep(seq_len(nrow(sim_i)), times = ncol(sim_i)),
      TIME = rep(times_i, each = nrow(sim_i)),
      DV   = as.vector(sim_i)
    )
  }

  # every patient failed (e.g. a covariate the data lacks): bind_rows() of an
  # empty list has no ID column, so skip before arrange() can error on it
  if (length(obs_rows) == 0) {
    message("  no usable patients for ", model_name, ", skipping NPDE/VPC")
    next
  }

  namobs <- bind_rows(obs_rows) |> arrange(ID, TIME)
  namsim <- bind_rows(sim_rows)

  namsim_npde <- namsim |>
    arrange(irep, ID, TIME) |>
    select(ID, TIME, DV)

  npde_results[[model_name]] <- tryCatch(
    npde::autonpde(
      namobs = as.data.frame(namobs),
      namsim = as.data.frame(namsim_npde),
      iid = "ID", ix = "TIME", iy = "DV",
      boolsave = FALSE, verbose = FALSE
    ),
    error = function(e) {
      message("  NPDE failed for ", model_name, ": ", conditionMessage(e))
      NULL
    }
  )

  vpc_plots[[model_name]] <- tryCatch(
    vpc::vpc(
      sim = namsim |> rename(id = ID, time = TIME, dv = DV, sim = irep) |> as.data.frame(),
      obs = namobs |> rename(id = ID, time = TIME, dv = DV) |> as.data.frame(),
      obs_cols = list(id = "id", idv = "time", dv = "dv"),
      sim_cols = list(id = "id", idv = "time", dv = "dv", sim = "sim"),
      show  = list(obs_dv = TRUE),
      title = model_name
    ),
    error = function(e) {
      message("  VPC failed for ", model_name, ": ", conditionMessage(e))
      NULL
    }
  )
}

npde_summary <- bind_rows(lapply(names(npde_results), function(model_name) {
  fit <- npde_results[[model_name]]
  if (is.null(fit)) return(NULL)
  g <- npde::gof.test(fit)
  pv <- g$p.value
  names(pv) <- trimws(names(pv))
  tibble(
    Model          = model_name,
    n_obs          = g$nobs,
    mean_npde      = g$mean,
    var_npde       = g$var,
    p_ttest        = unname(pv["t-test"]),
    p_fisher_var   = unname(pv["Fisher variance test"]),
    p_sw_normality = unname(pv["SW test of normality"]),
    p_global       = unname(pv["Global test"])
  )
})) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))

print(npde_summary, n = Inf)

npde_dir <- "Dalbavancin/NPDE"
dir.create(npde_dir, recursive = TRUE, showWarnings = FALSE)

for (model_name in names(npde_results)) {
  fit <- npde_results[[model_name]]
  if (is.null(fit)) next
  png(file.path(npde_dir, paste0(model_name, ".png")), width = 1000, height = 900, res = 130)
  plot(fit, which = "npde", main = model_name)
  dev.off()
}

vpc_dir <- "Dalbavancin/VPC"
dir.create(vpc_dir, recursive = TRUE, showWarnings = FALSE)

for (model_name in names(vpc_plots)) {
  p <- vpc_plots[[model_name]]
  if (is.null(p)) next
  ggsave(file.path(vpc_dir, paste0(model_name, ".png")), p,
         width = 8, height = 6, dpi = 150, bg = "white")
}

# MAP estimation ----------------------------------------------------------

map_data <- df_tdm1 ; map_label <- "1st TDM only"

results2 <- list()
m_out   <- list()
m_score <- list()
m_sir   <- list()

sir_run        <- TRUE
sir_n_sample   <- 1e4
sir_n_resample <- 1e3

obs_df <- map_data |>
  filter(EVID %in% c(0, 2), !is.na(DV)) |>
  transmute(ID, TIME, OBSERVED = DV, used_in_fit = EVID == 0) |>
  distinct()

models_to_use <- names(models_dalbavancin)

# posologyr gets no EVID == 2 rows: the held-out samples stay in obs_df and are
# scored against the MAP profile. That profile only runs to the last TIME + 1,
# so when the last held-out sample lies beyond the remaining rows it is kept as
# a zero-amount dose (same trick as "Fix last dose") to stretch the grid.
map_fit_data <- map_data |>
  group_by(ID) |>
  mutate(.pad = EVID == 2 &
           TIME == suppressWarnings(max(TIME[EVID == 2])) &
           TIME >  suppressWarnings(max(TIME[EVID != 2]))) |>
  ungroup() |>
  filter_out(EVID == 2 & !.pad) |>
  mutate(
    AMT  = replace(AMT,  .pad, 0),
    DUR  = replace(DUR,  .pad, 0),
    DV   = replace(DV,   .pad, NA),
    EVID = replace(EVID, .pad, 1)
  ) |>
  select(-.pad)

stopifnot(!any(map_fit_data$EVID == 2, na.rm = TRUE))

for (i in sort(unique(map_data$ID))) {
  patient_data_for_map <- map_fit_data |> filter(ID == i) |> arrange(TIME)

  obs_i <- obs_df |>
    filter(ID == i) |>
    select(TIME, OBSERVED, used_in_fit) |>
    distinct()

  results2[[as.character(i)]] <- list()

  for (model_name in models_to_use) {
    message("Testing model ", model_name, " for ID ", i)

    result2_i <- tryCatch({
      model <- models_dalbavancin[[model_name]]

      sim_results <- posologyr::poso_estim_map(patient_data_for_map,
                                               model,
                                               return_ofv   = TRUE,
                                               return_model = TRUE,
                                               nocb = FALSE)

      profile <- sim_results$model |>
        as_tibble() |>
        select(time, Cc, AUC) |>
        mutate(ID = i)

      grid <- profile |> distinct(time, .keep_all = TRUE) |> arrange(time)

      scored_i <- obs_i |>
        mutate(
          predicted = approx(grid$time, grid$Cc, xout = TIME, rule = 1)$y,
          ID = i,
          model_name = model_name,
          dataset = map_label,
          n_seen = sum(obs_i$used_in_fit)
        ) %>%
        rename(observed = OBSERVED)

      if (anyNA(scored_i$predicted))
        message("  ", model_name, " ID ", i, ": ",
                sum(is.na(scored_i$predicted)), " osservazione/i fuori dalla griglia temporale")

      sse <- scored_i |>
        filter(!is.na(predicted), used_in_fit) |>
        summarise(sse = sum((predicted - observed)^2)) |>
        pull(sse)

      n_occ_i <- dplyr::n_distinct(patient_data_for_map$OCC)
      k_i     <- nrow(model$omega) +
        if (is.null(model$pi_matrix)) 0L else nrow(model$pi_matrix) * n_occ_i

      sir_i <- NULL
      if (sir_run) {
        sir_i <- tryCatch({
          sir_fit <- posologyr::poso_estim_sir(patient_data_for_map,
                                               model,
                                               n_sample     = sir_n_sample,
                                               n_resample   = sir_n_resample,
                                               return_model = FALSE,
                                               nocb = FALSE)

          eta_names_i <- names(sim_results$eta)
          stopifnot(all(eta_names_i %in% names(sir_fit$eta)))

          om_i    <- model$omega[eta_names_i, eta_names_i, drop = FALSE]
          om_sd_i <- setNames(sqrt(diag(om_i)), eta_names_i)

          sir_fit$eta[, eta_names_i, drop = FALSE] |>
            as_tibble() |>
            mutate(draw = row_number(), .before = 1) |>
            pivot_longer(all_of(eta_names_i), names_to = "eta_name", values_to = "eta") |>
            mutate(
              omega_sd   = unname(om_sd_i[eta_name]),
              eta_z      = eta / omega_sd,
              eta_map    = as.numeric(sim_results$eta[eta_name]),
              ID         = i,
              model_name = model_name,
              dataset    = map_label,
              n_seen     = sum(obs_i$used_in_fit)
            )

        }, error = function(e) {
          message("  SIR failed for ", model_name, " ID ", i, ": ", conditionMessage(e))
          NULL
        })
      }

      list(
        fit    = sim_results,
        sir    = sir_i,
        scored = scored_i,
        tidy   = profile |>
          mutate(
            ofv        = sim_results$ofv,
            LL         = exp(-0.5 * ofv),
            AIC        = exp(-0.5 * ofv - k_i),
            SSE        = exp(-0.5 * sse),
            ll_exp     = -0.5 * ofv,
            aic_exp    = -0.5 * ofv - k_i,
            sse_exp    = -0.5 * sse,
            model_name = model_name,
            dataset    = map_label,
            n_seen     = sum(obs_i$used_in_fit)
          )
      )

    }, error = function(e) {
      message("  Model ", model_name, " failed for ID ", i, ": ", conditionMessage(e))
      NULL
    })

    results2[[as.character(i)]][[model_name]] <- result2_i$fit
    m_out[[paste(i, model_name, sep = "_")]]   <- result2_i$tidy
    m_score[[paste(i, model_name, sep = "_")]] <- result2_i$scored
    m_sir[[paste(i, model_name, sep = "_")]]   <- result2_i$sir
  }
}

sir_eta_tbl <- purrr::list_rbind(purrr::compact(m_sir))

# ETAs distribution -------------------------------------------------------

.omega_of <- function(model_name, eta) {
  stopifnot(!is.null(names(eta)), all(nzchar(names(eta))), !anyNA(names(eta)))
  om <- models_dalbavancin[[model_name]]$omega
  om[names(eta), names(eta), drop = FALSE]
}

eta_tbl <- purrr::imap(results2, function(models_i, id) {
  purrr::imap(purrr::compact(models_i), function(fit, model_name) {
    eta <- fit$eta
    om  <- .omega_of(model_name, eta)
    tibble(
      ID         = as.integer(id),
      model_name = model_name,
      eta_name   = names(eta),
      eta        = as.numeric(eta),
      omega_sd   = sqrt(diag(om)),
      eta_z      = as.numeric(eta) / sqrt(diag(om))
    )
  }) |> purrr::list_rbind()
}) |> purrr::list_rbind()

eta_panels <- eta_tbl |>
  group_by(model_name, eta_name) |>
  summarise(
    omega_sd = first(omega_sd),
    mean_eta = mean(eta),
    lim      = max(4 * omega_sd, 1.15 * max(abs(eta))),
    peak     = dnorm(0, 0, omega_sd),
    .groups  = "drop"
  )

prior_curves <- eta_panels |>
  mutate(x = purrr::map(lim, ~ seq(-.x, .x, length.out = 400))) |>
  tidyr::unnest(x) |>
  mutate(density = dnorm(x, 0, omega_sd))

eta_lines <- eta_tbl |>
  left_join(eta_panels |> select(model_name, eta_name, peak), by = c("model_name", "eta_name")) |>
  mutate(outside = abs(eta_z) > 1.96)

eta_labs <- eta_panels |> mutate(lab = sprintf("mean eta %+.2f", mean_eta))

plot_eta_prior <- ggplot(prior_curves, aes(x, density)) +
  geom_area(fill = "#4575b4", alpha = 0.13) +
  geom_line(colour = "#4575b4", linewidth = 0.8) +
  geom_segment(
    data = eta_lines,
    aes(x = eta, xend = eta, y = 0, yend = peak, colour = outside),
    linewidth = 0.55, alpha = 0.9, inherit.aes = FALSE
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey35") +
  geom_label(
    data = eta_labs, aes(x = -lim, y = peak, label = lab),
    hjust = 0, vjust = 1, size = 3.1, colour = "grey20",
    fill = "white", alpha = 0.75, linewidth = 0, lineheight = 0.95, inherit.aes = FALSE
  ) +
  scale_colour_manual(
    values = c(`FALSE` = "#1b7837", `TRUE` = "#b2182b"),
    labels = c(`FALSE` = "within the prior's central 95%", `TRUE` = "outside it"),
    name = NULL, drop = FALSE
  ) +
  scale_y_continuous(n.breaks = 3) +
  facet_wrap(~ model_name + eta_name, scales = "free") +
  labs(
    title    = "Estimated etas against the distribution each model assumes",
    subtitle = "Curve = the N(0, Omega_jj) declared by the model. Each vertical line is one patient's MAP eta.",
    x = "eta", y = "density"
  ) +
  theme_metrics +
  theme(legend.position = "top")

.SIR_MIN_UNIQUE <- 50

if (nrow(sir_eta_tbl) == 0) {
  message("sir_eta_tbl is empty (sir_run was FALSE): plot_eta_sir not built.")
  plot_eta_sir <- NULL
} else {
  sir_dens <- sir_eta_tbl |>
    group_by(ID, model_name, eta_name) |>
    mutate(weights_ok = dplyr::n_distinct(eta) >= .SIR_MIN_UNIQUE) |>
    ungroup() |>
    mutate(outside = abs(eta_map / omega_sd) > 1.96)

  sir_marks <- sir_dens |>
    group_by(ID, model_name, eta_name) |>
    summarise(
      eta_map    = first(eta_map),
      outside    = first(outside),
      weights_ok = first(weights_ok),
      sd_ratio   = sd(eta) / first(omega_sd),
      .groups    = "drop"
    ) |>
    mutate(lab = sprintf("MAP %+.2f\nSD ratio %.2f%s", eta_map, sd_ratio,
                         if_else(weights_ok, "", "\n(weights degenerated)")))

  out_dir <- "Dalbavancin/ETA/SIR"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  plot_eta_sir <- list()

  for (i in sort(unique(sir_dens$ID))) {
    dens_i  <- sir_dens  |> filter(ID == i)
    marks_i <- sir_marks |> filter(ID == i)

    prior_i <- prior_curves |> semi_join(marks_i, by = c("model_name", "eta_name"))

    p <- ggplot(prior_i, aes(x, density)) +
      geom_area(fill = "#4575b4", alpha = 0.13) +
      geom_line(colour = "#4575b4", linewidth = 0.8) +
      geom_density(
        data = dens_i,
        aes(x = eta, colour = outside, linetype = weights_ok),
        linewidth = 0.7, fill = NA, inherit.aes = FALSE
      ) +
      geom_vline(data = marks_i, aes(xintercept = eta_map, colour = outside),
                 linewidth = 0.5, show.legend = FALSE) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey35") +
      geom_label(
        data = marks_i, aes(x = -Inf, y = Inf, label = lab),
        hjust = -0.05, vjust = 1.1, size = 3, colour = "grey20",
        fill = "white", alpha = 0.75, linewidth = 0, lineheight = 0.95, inherit.aes = FALSE
      ) +
      scale_linetype_manual(
        values = c(`TRUE` = "solid", `FALSE` = "22"),
        labels = c(`TRUE`  = "SIR weights healthy", `FALSE` = "weights degenerated: width is noise"),
        name = NULL, drop = FALSE
      ) +
      scale_colour_manual(
        values = c(`FALSE` = "#1b7837", `TRUE` = "#b2182b"),
        labels = c(`FALSE` = "MAP eta within the prior's central 95%", `TRUE` = "MAP eta outside it"),
        name = NULL, drop = FALSE
      ) +
      scale_y_continuous(n.breaks = 3) +
      facet_wrap(~ model_name + eta_name, scales = "free", ncol = 4) +
      labs(
        title    = sprintf("Patient %s: posterior eta against the prior it was drawn from", i),
        subtitle = sprintf("Filled curve = N(0, Omega_jj). Line = SIR posterior (%d draws); vertical line = MAP eta. (%d observation(s))",
                           dplyr::n_distinct(dens_i$draw), first(dens_i$n_seen)),
        x = "eta", y = "density"
      ) +
      theme_metrics +
      theme(legend.position = "top", legend.box = "vertical")

    plot_eta_sir[[as.character(i)]] <- p

    n_rows <- ceiling(nrow(marks_i) / 4)
    ggsave(file.path(out_dir, paste0(i, ".png")), p,
           width = 14, height = 2.6 * n_rows + 2, dpi = 150, bg = "white")
  }
}

# Metrics -----------------------------------------------------------------

m_out_tot <- bind_rows(m_out)

scoring_rows <- bind_rows(m_score) %>%
  select(dataset, model_name, ID, TIME, n_seen, used_in_fit, observed, predicted)

# Model averaging ---------------------------------------------------------

ma_weights <- function(log_w) {
  z <- log_w - max(log_w, na.rm = TRUE)
  w <- exp(z)
  w / sum(w, na.rm = TRUE)
}

ma_fit_weights <- m_out_tot |>
  distinct(ID, model_name, ll_exp, aic_exp, sse_exp) |>
  group_by(ID) |>
  mutate(
    w_LL  = ma_weights(ll_exp),
    w_AIC = ma_weights(aic_exp),
    w_SSE = ma_weights(sse_exp)
  ) |>
  ungroup() |>
  select(ID, model_name, w_LL, w_AIC, w_SSE)

ma_scoring_rows <- scoring_rows |>
  filter(is.finite(predicted)) |>
  inner_join(ma_fit_weights, by = c("ID", "model_name")) |>
  group_by(dataset, ID, TIME, n_seen, used_in_fit, observed) |>
  summarise(
    MA_LL  = sum(predicted * w_LL)  / sum(w_LL),
    MA_AIC = sum(predicted * w_AIC) / sum(w_AIC),
    MA_SSE = sum(predicted * w_SSE) / sum(w_SSE),
    .groups = "drop"
  ) |>
  pivot_longer(starts_with("MA_"), names_to = "model_name", values_to = "predicted")

# Best model selection ----------------------------------------------------
# For each patient pick the single model that fits the TDM(s) used in the fit
# best, by the same three criteria that drive the averaging weights:
#   BEST_OFV = lowest objective function value
#   BEST_AIC = lowest OFV penalised by the number of estimated etas/kappas
#   BEST_SSE = lowest sum of squared errors on the fitted observations
# Ties go to the first model in the list.

.best_of <- function(crit, model_name)
  if (all(is.na(crit))) NA_character_ else model_name[which.max(crit)]

best_model_tbl <- m_out_tot |>
  distinct(ID, model_name, ll_exp, aic_exp, sse_exp) |>
  group_by(ID) |>
  summarise(
    n_models = n(),
    BEST_OFV = .best_of(ll_exp,  model_name),
    BEST_AIC = .best_of(aic_exp, model_name),
    BEST_SSE = .best_of(sse_exp, model_name),
    .groups  = "drop"
  )

# long form: one row per patient and criterion, used for the joins below
best_model_long <- best_model_tbl |>
  pivot_longer(starts_with("BEST_"), names_to = "selection", values_to = "model_name") |>
  filter(!is.na(model_name)) |>
  select(ID, selection, model_name)

# how often each model is the one selected
best_model_counts <- best_model_long |>
  count(selection, model_name) |>
  pivot_wider(names_from = selection, values_from = n, values_fill = 0) |>
  arrange(desc(BEST_OFV))

print(best_model_tbl, n = Inf)
print(best_model_counts, n = Inf)

best_scoring_rows <- scoring_rows |>
  filter(is.finite(predicted)) |>
  inner_join(best_model_long, by = c("ID", "model_name"),
             relationship = "many-to-many") |>
  mutate(model_name = selection) |>
  select(-selection)

scoring_rows <- bind_rows(scoring_rows, ma_scoring_rows, best_scoring_rows)

metrics_scope <- if (any(!scoring_rows$used_in_fit)) "out-of-sample" else "in-sample"
metrics_input <- scoring_rows %>%
  filter(if (metrics_scope == "out-of-sample") !used_in_fit else used_in_fit,
         is.finite(observed), is.finite(predicted), observed > 0)

.ci <- function(m, field, side)
  if (is.null(m[[field]])) NA_real_ else unname(m[[field]][[side]])

metrics_df <- metrics_input %>%
  split(metrics_input$model_name) %>%
  imap_dfr(function(d, nm) {
    m <- calculate_metrics(d, n_bootstrap = 10000, conf_level = 0.95, id_col = "ID")
    tibble(
      Model    = nm,
      n_scored = nrow(d),
      n_pts    = n_distinct(d$ID),
      Bias     = m$Bias, Bias_lo = .ci(m, "Bias_CI", "lower"),
      Bias_hi  = .ci(m, "Bias_CI", "upper"),
      rBias    = m$rBias, rBias_lo = .ci(m, "rBias_CI", "lower"),
      rBias_hi = .ci(m, "rBias_CI", "upper"),
      rRMSE    = m$rRMSE, rRMSE_lo = .ci(m, "rRMSE_CI", "lower"),
      rRMSE_hi = .ci(m, "rRMSE_CI", "upper"),
      MDPE     = m$MDPE, MDPE_lo = .ci(m, "MDPE_CI", "lower"),
      MDPE_hi  = .ci(m, "MDPE_CI", "upper"),
      MDAPE    = m$MDAPE, MDAPE_lo = .ci(m, "MDAPE_CI", "lower"),
      MDAPE_hi = .ci(m, "MDAPE_CI", "upper"),
      F20      = m$F20, F20_lo = .ci(m, "F20_CI", "lower"),
      F20_hi   = .ci(m, "F20_CI", "upper"),
      F30      = m$F30, F30_lo = .ci(m, "F30_CI", "lower"),
      F30_hi   = .ci(m, "F30_CI", "upper")
    )
  }) %>%
  mutate(dataset = paste(unique(scoring_rows$dataset), collapse = ", "),
         scope   = metrics_scope,
         across(where(is.numeric), ~ round(.x, 2))) %>%
  arrange(MDAPE)

print(metrics_df, n = Inf)

# MAP plots ---------------------------------------------------------------

metrics_plot_df <- metrics_df %>%
  mutate(bias_ok = abs(rBias) <= 20 & rBias_lo <= 0 & rBias_hi >= 0)

map_caption <- sprintf(
  "%s | %d patients",
  map_label, n_distinct(metrics_input$ID)
)

bias_levels_map <- metrics_plot_df %>% arrange(abs(rBias)) %>% pull(Model)

plot_rBias_map <- ggplot(metrics_plot_df %>% mutate(Model = factor(Model, levels = bias_levels_map)), aes(x = Model, y = rBias)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -20, ymax = 20,
           fill = "grey60", alpha = 0.18) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey20") +
  geom_errorbar(aes(ymin = rBias_lo, ymax = rBias_hi, colour = bias_ok),
                width = 0.25, linewidth = 0.7) +
  geom_point(aes(colour = bias_ok), size = 3.2) +
  geom_text(aes(y = rBias_hi, label = sprintf("%+.1f", rBias)),
            hjust = -0.4, size = 4, colour = "grey20") +
  scale_colour_manual(
    values = pass_cols, breaks = c("TRUE", "FALSE"),
    labels = c("meets criterion", "fails criterion"), name = NULL, drop = FALSE
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.20))) +
  coord_flip() +
  labs(title = "MAP bias: relative prediction error", subtitle = map_caption, x = NULL, y = "rBias (%)") +
  theme_metrics

rrmse_levels_map <- metrics_plot_df %>% arrange(rRMSE) %>% pull(Model)

plot_rRMSE_map <- ggplot(metrics_plot_df %>% mutate(Model = factor(Model, levels = rrmse_levels_map)), aes(x = Model, y = rRMSE)) +
  geom_col(fill = "#4575b4", width = 0.7, alpha = 0.8) +
  geom_point() +
  # geom_errorbar(aes(ymin = rRMSE_lo, ymax = rRMSE_hi),
  #               width = 0.25, linewidth = 0.6, colour = "grey20") +
  geom_text(aes(y = rRMSE, label = sprintf("%.1f", rRMSE)),
            hjust = -0.3, size = 4, colour = "grey20") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
  coord_flip() +
  labs(title = "MAP precision: relative RMSE", subtitle = map_caption, x = NULL, y = "rRMSE (%)") +
  theme_metrics

mdape_levels_map <- metrics_plot_df %>% arrange(MDAPE) %>% pull(Model)

plot_MDAPE_map <- ggplot(metrics_plot_df %>% mutate(Model = factor(Model, levels = mdape_levels_map)), aes(x = Model, y = MDAPE)) +
  geom_col(fill = "#4575b4", width = 0.7, alpha = 0.8) +
  geom_point() +
  # geom_errorbar(aes(ymin = MDAPE_lo, ymax = MDAPE_hi),
  #               width = 0.25, linewidth = 0.6, colour = "grey20") +
  geom_text(aes(y = MDAPE, label = sprintf("%.1f", MDAPE)),
            hjust = -0.3, size = 4, colour = "grey20") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
  coord_flip() +
  labs(title = "MAP precision: median absolute relative prediction error", subtitle = map_caption,
       x = NULL, y = "MDAPE (%)") +
  theme_metrics

f_levels_map <- metrics_plot_df %>% mutate(.rank = (F20 + F30) / 2) %>% arrange(.rank) %>% pull(Model)

f_df_map <- metrics_plot_df %>%
  transmute(
    Model,
    F20_est = F20, F20_lo = F20_lo, F20_hi = F20_hi,
    F30_est = F30, F30_lo = F30_lo, F30_hi = F30_hi
  ) %>%
  mutate(Model = factor(Model, levels = f_levels_map)) %>%
  pivot_longer(cols = -Model, names_to = c("Band", ".value"), names_sep = "_")

plot_F_map <- ggplot(f_df_map, aes(x = Model, y = est, fill = Band)) +
  #geom_point(position = position_dodge(width = 0.75)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  # geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.75),
  #               width = 0.25, linewidth = 0.6, colour = "grey20") +
  geom_text(aes(y = est + 0.1, label = sprintf("%.0f", est)),
            position = position_dodge(width = 0.75), hjust = -0.3, size = 3.5, colour = "grey20") +
  scale_fill_manual(
    values = c(F20 = "#a6bddb", F30 = "#2b8cbe"),
    labels = c(F20 = "within +/-20%", F30 = "within +/-30%"), name = NULL
  ) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.12))) +
  coord_flip() +
  labs(title = "MAP accuracy: samples predicted within +/-20% and +/-30%", subtitle = map_caption, x = NULL, y = "Samples (%)") +
  theme_metrics

# MAP metrics panel -------------------------------------------------------
# bias, rRMSE, MDAPE and F20/F30 in one figure; the shared caption replaces
# the per-panel subtitles

library(patchwork)

plot_map_metrics <- (plot_rBias_map + plot_rRMSE_map) / (plot_MDAPE_map + plot_F_map) +
  plot_annotation(
    title    = "A posteriori (MAP) predictive performance",
    subtitle = map_caption,
    tag_levels = "A",
    theme = theme(plot.title    = element_text(size = 20, face = "bold"),
                  plot.subtitle = element_text(size = 14, colour = "grey30"))
  ) &
  labs(subtitle = NULL)

dir.create("Dalbavancin/Metrics", recursive = TRUE, showWarnings = FALSE)
ggsave("Dalbavancin/Metrics/MAP_metrics.png", plot_map_metrics,
       width = 20, height = 15, dpi = 300, bg = "white")

# A priori vs MAP on the same samples -------------------------------------
# Both predictions are scored on exactly the same held-out samples (inner join
# on model, ID and TIME), so the two methods are directly comparable.
# Patients are also split by the kind of sample MAP was fitted on: a sample
# drawn within `peak_window_h` of the end of an infusion mostly informs the
# central volume, not clearance, and can mislead the prediction weeks later.

peak_window_h <- 1

fitted_sample_type <- map_data |>
  arrange(ID, TIME) |>
  group_by(ID) |>
  summarise(
    t_fit    = TIME[EVID == 0 & !is.na(DV)][1],
    end_inf  = suppressWarnings(max((TIME + DUR)[EVID == 1 & AMT > 0 & TIME <= t_fit])),
    .groups  = "drop"
  ) |>
  mutate(
    h_after_infusion = t_fit - end_inf,
    fitted_on        = if_else(h_after_infusion <= peak_window_h,
                               "Peak-fitted", "Trough-fitted")
  )

print(fitted_sample_type |> count(fitted_on))

apriori_rows <- bind_rows(combined_results, .id = "model_name") |>
  filter(!is.na(DV), is.finite(Cc)) |>
  distinct(model_name, ID, TIME = time, predicted_apriori = Cc)

compare_rows <- metrics_input |>
  filter(model_name %in% names(models_dalbavancin)) |>
  select(model_name, ID, TIME, observed, predicted_map = predicted) |>
  inner_join(apriori_rows, by = c("model_name", "ID", "TIME")) |>
  left_join(fitted_sample_type |> select(ID, fitted_on), by = "ID")

n_unmatched <- nrow(metrics_input |> filter(model_name %in% names(models_dalbavancin))) -
  nrow(compare_rows)
if (n_unmatched > 0)
  warning(n_unmatched, " MAP-scored sample(s) have no a priori prediction at the same time")

compare_rows_long <- compare_rows |>
  pivot_longer(c(predicted_apriori, predicted_map),
               names_to = "method", names_prefix = "predicted_",
               values_to = "predicted") |>
  mutate(method = recode(method, apriori = "A priori", map = "MAP"))

compare_groups <- bind_rows(
  compare_rows_long |> mutate(subgroup = "All patients"),
  compare_rows_long |> mutate(subgroup = fitted_on)
)

compare_metrics_df <- compare_groups |>
  group_by(subgroup, model_name, method) |>
  group_modify(function(d, key) {
    m <- calculate_metrics(d, n_bootstrap = 10000, conf_level = 0.95, id_col = "ID")
    tibble(
      n_scored = nrow(d), n_pts = n_distinct(d$ID),
      rBias = m$rBias, rBias_lo = .ci(m, "rBias_CI", "lower"), rBias_hi = .ci(m, "rBias_CI", "upper"),
      rRMSE = m$rRMSE, rRMSE_lo = .ci(m, "rRMSE_CI", "lower"), rRMSE_hi = .ci(m, "rRMSE_CI", "upper"),
      MDAPE = m$MDAPE, MDAPE_lo = .ci(m, "MDAPE_CI", "lower"), MDAPE_hi = .ci(m, "MDAPE_CI", "upper"),
      F20   = m$F20,   F30   = m$F30
    )
  }) |>
  ungroup() |>
  mutate(across(where(is.double), ~ round(.x, 2)),
         subgroup = factor(subgroup, levels = c("All patients", "Trough-fitted", "Peak-fitted")))

compare_metrics_wide <- compare_metrics_df |>
  select(subgroup, model_name, method, n_pts, rBias, rRMSE, MDAPE, F20) |>
  pivot_wider(names_from = method, values_from = c(rBias, rRMSE, MDAPE, F20)) |>
  mutate(MAP_better_rRMSE = `rRMSE_MAP` < `rRMSE_A priori`,
         MAP_better_MDAPE = `MDAPE_MAP` < `MDAPE_A priori`) |>
  arrange(subgroup, `rRMSE_MAP`)

print(compare_metrics_wide, n = Inf, width = Inf)

compare_caption <- sprintf(
  "%s | same held-out samples | peak-fitted = fitted TDM <= %g h after end of infusion",
  map_label, peak_window_h
)
compare_cols <- c("A priori" = "grey55", "MAP" = "#2b8cbe")
compare_levels <- compare_metrics_df |>
  filter(subgroup == "All patients", method == "MAP") |>
  arrange(desc(rRMSE)) |> pull(model_name)

plot_rRMSE_compare <- ggplot(
  compare_metrics_df |> mutate(model_name = factor(model_name, levels = compare_levels)),
  aes(x = model_name, y = rRMSE, colour = method)) +
  geom_errorbar(aes(ymin = rRMSE_lo, ymax = rRMSE_hi),
                position = position_dodge(width = 0.6), width = 0.25, linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.6), size = 2.8) +
  scale_colour_manual(values = compare_cols, name = NULL) +
  coord_flip() +
  facet_wrap(~ subgroup, nrow = 1) +
  labs(title = "A priori vs MAP: relative RMSE", subtitle = compare_caption,
       x = NULL, y = "rRMSE (%)") +
  theme_metrics

plot_MDAPE_compare <- ggplot(
  compare_metrics_df |> mutate(model_name = factor(model_name, levels = compare_levels)),
  aes(x = model_name, y = MDAPE, colour = method)) +
  geom_errorbar(aes(ymin = MDAPE_lo, ymax = MDAPE_hi),
                position = position_dodge(width = 0.6), width = 0.25, linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.6), size = 2.8) +
  scale_colour_manual(values = compare_cols, name = NULL) +
  coord_flip() +
  facet_wrap(~ subgroup, nrow = 1) +
  labs(title = "A priori vs MAP: median absolute relative prediction error", subtitle = compare_caption,
       x = NULL, y = "MDAPE (%)") +
  theme_metrics

plot_rBias_compare <- ggplot(
  compare_metrics_df |> mutate(model_name = factor(model_name, levels = compare_levels)),
  aes(x = model_name, y = rBias, colour = method)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -20, ymax = 20,
           fill = "grey60", alpha = 0.18) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey20") +
  geom_errorbar(aes(ymin = rBias_lo, ymax = rBias_hi),
                position = position_dodge(width = 0.6), width = 0.25, linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.6), size = 2.8) +
  scale_colour_manual(values = compare_cols, name = NULL) +
  coord_flip() +
  facet_wrap(~ subgroup, nrow = 1) +
  labs(title = "A priori vs MAP: relative bias", subtitle = compare_caption,
       x = NULL, y = "rBias (%)") +
  theme_metrics

# Model averaging profiles ------------------------------------------------

df_final <- m_out_tot %>%
  group_by(ID, time) %>%
  mutate(
    w_LL   = ma_weights(ll_exp),
    w_AIC  = ma_weights(aic_exp),
    w_SSE  = ma_weights(sse_exp),
    MA_LL  = sum(Cc * w_LL,  na.rm = TRUE),
    MA_AIC = sum(Cc * w_AIC, na.rm = TRUE),
    MA_SSE = sum(Cc * w_SSE, na.rm = TRUE)
  ) %>%
  ungroup()

df_final_MA <- df_final |>
  select(ID, time, starts_with("MA_")) |>
  distinct() |>
  pivot_longer(cols = -c(ID, time)) |>
  rename(model_name = name, Cc = value)

# profile of the model selected for each patient under each criterion; the
# facet title carries the name of the model that was picked
df_final_BEST <- m_out_tot |>
  select(ID, time, model_name, Cc) |>
  inner_join(best_model_long, by = c("ID", "model_name"),
             relationship = "many-to-many") |>
  mutate(model_name = paste0(selection, " (", model_name, ")")) |>
  select(ID, time, model_name, Cc)

df_final <- bind_rows(df_final, df_final_MA, df_final_BEST)

dir.create("Dalbavancin/Concentration/MAP", recursive = TRUE, showWarnings = FALSE)

for (i in sort(unique(df_final$ID))) {
  ggplot(df_final |> filter(ID == i), aes(x = time, y = Cc, group = ID)) +
    geom_line() +
    geom_point(data = obs_df |> filter(ID == i), aes(x = TIME, y = OBSERVED, group = ID),
               size = 1, colour = "brown", na.rm = TRUE) +
    theme_minimal() +
    facet_wrap(~ model_name, scales = "free")

  ggsave(paste0("Dalbavancin/Concentration/MAP/", i, ".png"))
}
