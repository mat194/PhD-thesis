library(shiny)
library(DT)
library(shinyjs)
library(tidyverse)
library(posologyr)
library(lubridate)
library(lotri)
library(rxode2)
library(plotly)
library(shinycssloaders)
library(shinydashboard)
library(shinyWidgets)
library(shinydashboardPlus)
library(shinyFeedback)
library(shinyBS)
library(waiter)
library(shinyalert)
library(shinybusy)

options(scipen = 999)
rxode2::setRxThreads(2L)

`%||%` <- function(a, b) if (!is.null(a)) a else b

message(format(Sys.time(), "[%H:%M:%S]"), " Sourcing meropenem_models.R...")
source("meropenem_models.R")
message(format(Sys.time(), "[%H:%M:%S]"), " meropenem_models.R loaded — ",
        length(meropenem_models), " models")

# ── Helper functions ──────────────────────────────────────────────────────────

calculate_ibw <- function(height_cm, gender) {
  h_in <- height_cm / 2.54
  if (gender == "male") 50 + 2.3 * (h_in - 60)
  else 45.5 + 2.3 * (h_in - 60)
}

calculate_lbm <- function(weight_kg, height_cm, gender) {
  bmi <- weight_kg / (height_cm / 100)^2
  if (gender == "male") (9270 * weight_kg) / (6680 + 216 * bmi)
  else (9270 * weight_kg) / (8780 + 244 * bmi)
}

calculate_clcr <- function(age, weight_kg, scr_mg_dl, gender) {
  cl <- (140 - age) * weight_kg / (72 * scr_mg_dl)
  if (gender == "female") cl * 0.85 else cl
}

calculate_egfr_ckd_epi <- function(age, scr_mg_dl, gender) {
  if (gender == "male") { kappa <- 0.9; alpha <- -0.302 }
  else                  { kappa <- 0.7; alpha <- -0.241 }
  ratio <- scr_mg_dl / kappa
  egfr  <- 142 * min(ratio, 1)^alpha * max(ratio, 1)^(-1.200) * 0.9938^age
  if (gender == "female") egfr * 1.012 else egfr
}

calculate_egfr_mdrd <- function(age, scr_mg_dl, gender) {
  186.3 * scr_mg_dl^(-1.154) * age^(-0.203) * ifelse(gender == "female", 0.742, 1)
}

# posologyr generic add/remove observer
meroRegisterAddRemove <- function(input, output, session, input_add, input_remove,
                                  input_time, input_value, var_name, var_col, rv,
                                  time_format = "%d/%m/%Y %H:%M") {
  observeEvent(input[[input_add]], {
    new_entry <- tibble(
      TIME    = as.POSIXct(input[[input_time]], format = time_format),
      !!var_col := input[[input_value]]
    ) %>% distinct(TIME, .keep_all = TRUE)
    if (!any(rv[[var_name]]$TIME == new_entry$TIME))
      rv[[var_name]] <- bind_rows(rv[[var_name]], new_entry)
  })
  observeEvent(input[[input_remove]], {
    if (nrow(rv[[var_name]]) > 0)
      rv[[var_name]] <- rv[[var_name]][-nrow(rv[[var_name]]), ]
  })
}

meroAddRemoveButtons <- function(add_id, remove_id, width = 2) {
  column(width, br(),
    actionButton(add_id,    "+", class = "btn btn-success btn-xs"),
    actionButton(remove_id, "-", class = "btn btn-danger  btn-xs")
  )
}

# ── Model / patient-type mapping ──────────────────────────────────────────────

# Source population of every model, shown next to its name in the selector.
# "mixed" = the source cohort contained both CRRT and non-CRRT patients and the
# model has an explicit CRRT/RRT switch, so it is valid on either side of it.
model_population <- c(
  An_2023              = "mixed ICU + CRRT (CRRT switch)",
  Boonpeng_2022        = "general ICU, sepsis/shock",
  Burger_2018          = "mixed ICU + CRRT (CRRT switch)",
  Chung_2017           = "hospitalised nonobese / obese / morbidly obese",
  Ehmann_2019          = "general ICU, no RRT",
  Eisert_2021          = "general ICU",
  Gijsen_2022          = "general ICU",
  Grensemann_2020      = "ACLF ± RRT",
  Hanberg_2018         = "general ICU",
  Isla_2008            = "CRRT only (CVVH/CVVHDF)",
  Jaruratanasirikul_2015 = "severe sepsis (no sigma → excluded)",
  Kang_2022            = "mixed ICU + CRRT (CRRT switch)",
  Lan_2022             = "critically ill, pulmonary infection",
  Lee_2021             = "general ICU ± ECMO",
  Ha_Lee_2021          = "ECMO",
  Minichmayr_2018      = "general ICU",
  Yoko_2020            = "general ICU",
  OJeanson_2021        = "mixed ICU + RRT (modality switch)",
  Onichimowski_2020    = "CRRT only",
  Padulles_Zamora_2019 = "general ICU",
  Roberts_2009         = "general ICU",
  Selig_2022           = "burns ± CVVH",
  Shekar_2014          = "ECMO ± RRT (RRT switch)",
  Ulldemolins_2015     = "CRRT only, septic shock",
  Westermann_2021      = "SLED + CVVHD, continuous infusion",
  Wicha_2024           = "CNS infection (plasma + CSF)",
  Rancic_2024          = "general ICU (implausible V → excluded)",
  Troisi_2024          = "general ICU, continuous infusion"
)

model_by_type <- list(
  # General ICU: cohorts without renal replacement, plus the non-CRRT branch of
  # the mixed-cohort models (their CRRT/RRT switch stays 0 here).
  # Excluded from defaults: Jaruratanasirikul_2015 (sigma = 0 -> MAP likelihood
  # undefined) and Rancic_2024 (published V = 2.05 L, non-physiological).
  "General ICU" = c(
    "Ehmann_2019", "Eisert_2021", "Gijsen_2022", "Hanberg_2018",
    "Lee_2021", "Minichmayr_2018", "Padulles_Zamora_2019",
    "Roberts_2009", "Yoko_2020", "Troisi_2024",
    "Chung_2017",         # obesity cohort: CrCl only, no body-size term
    "Lan_2022",           # pulmonary infection: CKD-EPI eGFR on CL
    "Boonpeng_2022",      # CrCl + ALB + shock flag
    "An_2023", "Burger_2018", "Kang_2022"   # mixed cohorts, CRRT switch = 0
  ),
  # CRRT / CVVHDF: CRRT-only cohorts plus the mixed-cohort models with their
  # CRRT switch = 1 (auto-set when this patient type is selected).
  "CRRT / CVVHDF" = c(
    "Isla_2008",          # CRRT-only: measured CLCR + septic/polytrauma
    "Onichimowski_2020",  # CRRT-only: albumin on V1
    "Ulldemolins_2015",   # CRRT-only, septic shock: residual diuresis on CL
    "An_2023", "Burger_2018", "Kang_2022"   # mixed cohorts, CRRT switch = 1
  ),
  # Prolonged intermittent / semi-continuous RRT (SLED, PIRRT) — modality flags
  # + session timing. Neither model covers classical 4-h intermittent HD:
  # Westermann_2021 was built on SLED + CVVHD (and under continuous infusion),
  # and OJeanson_2021 has no IHD indicator, only continuous / semi-continuous.
  "Prolonged intermittent RRT (SLED / semi-continuous)" = c(
    "OJeanson_2021", "Westermann_2021"
  ),
  # ECMO: Ha_Lee has the ECMO flow covariate; Shekar_2014 is an ECMO-matched
  # cohort with an RRT switch (tick 'any RRT' if the ECMO patient is dialysed).
  "ECMO" = c("Ha_Lee_2021", "Shekar_2014"),
  # Burns: burn patients ± CVVH — TBSA + LBM covariates
  "Burns" = c("Selig_2022"),
  # ACLF: acute-on-chronic liver failure — ACLF binary flag
  "Acute-on-Chronic Liver Failure (ACLF)" = c("Grensemann_2020"),
  # CNS infection: meningitis / ventriculitis — CSF IL-6 covariate
  "CNS Infection" = c("Wicha_2024")
)

# Mapping: which covariate names require which UI input group
# Used by the dynamic special-covariate renderUI
cov_to_group <- list(
  crrt     = c("CRRT", "Qfd"),
  rrt      = c("RRT"),
  cvvh     = c("CVVH", "CL_CVVH"),
  burns    = c("BURN", "TBSA"),
  aclf     = c("ACLF"),
  shock    = c("shock"),
  sepsis   = c("SEPSIS"),
  clcrurine = c("CLCR_urine"),
  ecmo     = c("LPM"),
  csf      = c("IL6_CSF"),
  diur     = c("DIUR"),
  dialysis = c("DIA_C", "DIA_SC"),   # RRT modality indicator (OJeanson_2021)
  dialsess = c("t_Dial"),            # session timing (Westermann_2021)
  comorbid = c("WBC", "HTA", "VAN", "COL")
)

# EBE (MAP eta) of the best model against its prior N(0, omega), one panel per
# eta -- same plot as the Dalbavancin app's build_eta_plot(). KAPPA_* (IOV) are
# excluded: they are occasion effects with their own prior (pi_matrix).
# Etas with a zero/fixed variance have no prior curve and are skipped.
build_eta_plot <- function(eta, model) {
  eta <- eta[!grepl("^KAPPA_", names(eta))]
  eta <- eta[names(eta) %in% rownames(model$omega)]
  om  <- model$omega[names(eta), names(eta), drop = FALSE]

  tbl <- tibble(eta_name = names(eta), eta = as.numeric(eta), omega_sd = sqrt(diag(om))) %>%
    filter(is.finite(omega_sd), omega_sd > 0) %>%
    mutate(
      eta_z   = eta / omega_sd,
      outside = abs(eta_z) > 1.96,
      lim     = pmax(4 * omega_sd, 1.15 * abs(eta)),   # keep an extreme EBE on screen
      peak    = dnorm(0, 0, omega_sd),
      lab     = sprintf("EBE %+.2f (%.1f SD)", eta, eta_z)
    )
  if (nrow(tbl) == 0)
    return(ggplot() + annotate("text", x = 0, y = 0, label = "No etas with a prior variance") +
             theme_void())

  curves <- tbl %>%
    mutate(x = purrr::map(lim, ~ seq(-.x, .x, length.out = 400))) %>%
    tidyr::unnest(x) %>%
    mutate(density = dnorm(x, 0, omega_sd))

  ggplot(curves, aes(x, density)) +
    geom_area(fill = "#4575b4", alpha = 0.13) +
    geom_line(colour = "#4575b4", linewidth = 0.8) +
    geom_segment(data = tbl, aes(x = eta, xend = eta, y = 0, yend = peak, colour = outside),
                 linewidth = 1, inherit.aes = FALSE) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey35") +
    geom_label(data = tbl, aes(x = lim, y = peak, label = lab), hjust = 1, vjust = 1, size = 3.3,
               fill = "white", alpha = 0.75, linewidth = 0, inherit.aes = FALSE) +
    scale_colour_manual(
      values = c(`FALSE` = "#1b7837", `TRUE` = "#b2182b"),
      labels = c(`FALSE` = "within the prior's central 95%", `TRUE` = "outside it"),
      name = NULL, drop = FALSE) +
    facet_wrap(~ eta_name, scales = "free") +
    labs(title = NULL,
         subtitle = "Curve = N(0, omega) declared by the model; vertical line = this patient's EBE",
         x = NULL, y = NULL) +
    theme_minimal(base_size = 13) +
    theme(legend.position = "top")
}

calculate_metrics <- function(data, model_name) {
  N         <- nrow(data)
  predicted <- data$Cc
  observed  <- data$Cc_observed
  rPE   <- (predicted - observed) / ((predicted + observed) / 2)
  rBias <- mean(rPE) * 100
  rRMSE <- sqrt(mean(rPE^2)) * 100
  tibble(model_name = model_name, rBias = rBias, rRMSE = rRMSE,
         weight = data$weight[1])
}

en_months <- c("January","February","March","April","May","June",
               "July","August","September","October","November","December")

# ── UI ────────────────────────────────────────────────────────────────────────

ui <- dashboardPage(
  dashboardHeader(title = tagList(
    span(class = "logo-lg", "Meropenem"),
    icon("pills", class = "fa-lg")
  )),

  dashboardSidebar(sidebarMenu(
    menuItem("Patient Info",       tabName = "patient_info",       icon = icon("user")),
    menuItem("Dose Regimen",       tabName = "dose_regimen",       icon = icon("pills")),
    menuItem("Model Targets",      tabName = "model_targets",      icon = icon("bullseye")),
    menuItem("Model Specification",tabName = "model_specification",icon = icon("cogs")),
    menuItem("Report / Load / Save",tabName = "report",            icon = icon("file-pdf")),
    hr()
  )),

  dashboardBody(
    useShinyjs(),
    useShinyFeedback(),

    tabItems(

      # ── Patient Info ─────────────────────────────────────────────────────────
      tabItem(tabName = "patient_info", fluidRow(
        column(width = 8,
          box(width = 12, solidHeader = TRUE, status = "primary",
            fluidRow(
              column(4, numericInput("age",    "Age (years)",   value = 65)),
              column(4, selectInput("gender",  "Gender",
                                   choices = c("male","female"), selected = "male")),
              column(4, numericInput("height", "Height (cm)",   value = 170))
            ),

            h4("Patient type"),
            fluidRow(column(6,
              selectInput("patient_type", NULL,
                          choices  = names(model_by_type),
                          selected = "General ICU",
                          width    = "100%"),
              helpText("Selects the most appropriate default models. ",
                       "You can override the selection in the Model Specification tab.")
            )),

            # Special covariates — rendered dynamically based on selected models
            uiOutput("special_covs_ui"),

            hr(),

            h4("Weight"),
            fluidRow(
              column(4, airDatepickerInput("weight_time", "Day of record",
                                          value = Sys.Date(), width = "100%")),
              column(4, numericInput("weight", "Weight (kg)", value = 70)),
              meroAddRemoveButtons("addWeight", "removeWeight", 4)
            ),

            h4("Serum creatinine"),
            fluidRow(
              column(4, airDatepickerInput("creatinine_time", "Day of record",
                                          value = Sys.Date(), width = "100%")),
              column(4, numericInput("creatinine", "Serum Cr (mg/dL)", value = 0.9)),
              meroAddRemoveButtons("addCreatinine", "removeCreatinine", 4)
            ),

            h4("Albumin"),
            fluidRow(
              column(4, airDatepickerInput("albumin_time", "Day of record",
                                          value = Sys.Date(), width = "100%")),
              column(4, numericInput("albumin", "Albumin (g/dL)", value = 4.0)),
              meroAddRemoveButtons("addAlbumin", "removeAlbumin", 4)
            ),

            h4("TDM"),
            fluidRow(
              column(4, airDatepickerInput("tdm_time", "Date/time",
                                          value = Sys.time(), timepicker = TRUE,
                                          timepickerOpts = timepickerOptions(
                                            hoursStep = 1, minutesStep = 10),
                                          width = "100%")),
              column(4, numericInput("tdm", "TDM (mg/L)", value = 0)),
              meroAddRemoveButtons("addTDM", "removeTDM", 4)
            )
          )
        ),

        column(width = 4,
          box(title = "Patient data", width = 12, solidHeader = TRUE,
              status = "primary", collapsible = TRUE,
            DTOutput("TableWT"),        hr(),
            DTOutput("TableCreatinine"),hr(),
            DTOutput("TableAlbumin"),   hr(),
            DTOutput("TableTDM")
          )
        )
      )),

      # ── Dose Regimen ─────────────────────────────────────────────────────────
      tabItem(tabName = "dose_regimen", fluidRow(
        column(width = 6,
          box(width = 12, solidHeader = TRUE, status = "primary",
            h4("Add regimen block"),
            fluidRow(
              column(6, airDatepickerInput("regimen_start", "Start date/time",
                                          value = Sys.time(), timepicker = TRUE,
                                          timepickerOpts = timepickerOptions(
                                            hoursStep = 1, minutesStep = 5),
                                          width = "100%")),
              column(6, numericInput("regimen_dose", "Dose (mg)", value = 1000))
            ),
            fluidRow(
              column(4, selectInput("regimen_interval", "Interval (h)",
                                   choices = c(6, 8, 12, 24), selected = 8)),
              column(4, numericInput("regimen_dur", "Infusion duration (h)",
                                    value = 3, min = 0.5, max = 8, step = 0.5)),
              column(4, numericInput("regimen_n", "Number of doses", value = 6))
            ),
            fluidRow(
              column(6, actionButton("addRegimen",    "Add regimen",
                                    class = "btn btn-success", style = "width:100%")),
              column(6, actionButton("removeRegimen", "Remove last",
                                    class = "btn btn-danger",  style = "width:100%"))
            )
          )
        ),
        column(width = 6,
          box(title = "Regimen blocks", width = 12, solidHeader = TRUE,
              status = "primary",
            DTOutput("regimenTable"),
            hr(),
            h5("Expanded doses"),
            DTOutput("expandedDoseTable")
          )
        )
      )),

      # ── Model Targets ─────────────────────────────────────────────────────────
      tabItem(tabName = "model_targets", fluidRow(column(width = 12,
        box(width = 12, solidHeader = TRUE, status = "primary",
          fluidRow(
            column(4,
              numericInput("target_mic",     "MIC (mg/L)",              value = 4),
              numericInput("mic_multiplier", "MIC multiplier (× MIC)",  value = 8),
              numericInput("target_pct",     "Target %fT>xMIC",         value = 100),
              numericInput("protein_binding","Protein binding (%)",      value = 2),
              actionButton("reset_target", "Reset",
                           class = "btn-primary", style = "width:100%;color:white;")
            ),
            column(8,
              tags$h4("Explanation of targets"),
              tags$p("The target is the percentage of the dosing interval during which the free ",
                     "meropenem concentration exceeds x × MIC."),
              tags$p("For static kill, a typical target is 40% fT>MIC; for bactericidal effect ",
                     "100% fT>MIC (or fT>4×MIC) is often recommended in critically ill patients."),
              tags$p("Meropenem protein binding is approximately 2%, so the free fraction is ~0.98. ",
                     "Extended infusions (3–4 h) substantially improve target attainment.")
            )
          )
        )
      ))),

      # ── Model Specification ───────────────────────────────────────────────────
      tabItem(tabName = "model_specification",
        box(width = 12, solidHeader = TRUE, status = "primary", collapsible = FALSE,
          fluidRow(
            column(4,
              tags$label("Models included in model averaging"),
              uiOutput("model_checkboxes")
            ),
            column(8,
              tags$p("Models are pre-selected based on the patient type and available covariates. ",
                     "You may override the selection here.")
            )
          )
        )
      ),

      # ── Report ────────────────────────────────────────────────────────────────
      tabItem(tabName = "report",
        box(title = "Report management", width = 12, solidHeader = TRUE,
            status = "primary",
          textInput("report_name", "Report name", value = "Meropenem Report"),
          fluidRow(
            column(4, downloadButton("save_state", "Save state",
                                    icon = icon("save"), class = "btn-primary",
                                    style = "width:100%;color:white;")),
            column(4, fileInput("load_state", label = NULL,
                                buttonLabel = "Load state", accept = ".zip",
                                width = "100%"))
          )
        )
      )
    ),

    # ── Always-visible output section ─────────────────────────────────────────
    fluidRow(column(width = 12,
      box(width = 12, solidHeader = TRUE, status = "primary", collapsible = FALSE,
        actionButton("calculate_button", "Run calculation",
                     class = "btn btn-primary btn-lg"),
        br(), br(),
        uiOutput("message"),
        br(),
        plotlyOutput("concentrationPlot",  height = "400px"),
        br(),
        plotlyOutput("concentrationPlot2", height = "400px"),
        br(),
        plotlyOutput("tmic_plot",          height = "300px"),
        br(),
        uiOutput("box_tmic_summary"),
        br(),
        uiOutput("box_dose_rec"),
        br(),
        uiOutput("box_eta")
      )
    )),

    scrollToTop = TRUE,
    preloader  = list(html = spin_1(), color = "gray")
  )
)


# ── Server ────────────────────────────────────────────────────────────────────

server <- function(input, output, session) {

  # ── Disclaimer modal ────────────────────────────────────────────────────────
  showModal(modalDialog(
    title = "Meropenem Precision Dosing Tool",
    p("Disclaimer: This tool is for informational purposes only and intended for ",
      "use by health care professionals. It is not a substitute for professional ",
      "medical advice, diagnosis, or treatment."),
    footer = tagList(fluidRow(
      column(3, checkboxInput("accept",  "I understand", value = FALSE)),
      column(9, actionButton("confirm", "Confirm", class = "btn-primary"))
    )),
    easyClose = FALSE, size = "m"
  ))

  shinyjs::disable("confirm")
  observeEvent(input$accept,  {
    if (input$accept) shinyjs::enable("confirm") else shinyjs::disable("confirm")
  })
  observeEvent(input$confirm, removeModal())

  # ── Reactive values ─────────────────────────────────────────────────────────
  rv <- reactiveValues(
    weights     = tibble(TIME = as.POSIXct(character()), WT        = numeric()),
    creatinines = tibble(TIME = as.POSIXct(character()), CREATININE= numeric()),
    albumins    = tibble(TIME = as.POSIXct(character()), ALBUMIN   = numeric()),
    tdm         = tibble(TIME = as.POSIXct(character()), DV        = numeric(),
                         DVID = character()),
    regimens    = tibble(
      START_TIME = as.POSIXct(character()),
      AMT        = numeric(),
      INTERVAL_H = numeric(),
      DUR_H      = numeric(),
      N_DOSES    = integer()
    )
  )

  # ── Time-varying covariate handlers ─────────────────────────────────────────
  purrr::walk(list(
    list(add="addWeight",     remove="removeWeight",     time="weight_time",
         value="weight",      var="weights",     col="WT"),
    list(add="addCreatinine", remove="removeCreatinine", time="creatinine_time",
         value="creatinine",  var="creatinines", col="CREATININE"),
    list(add="addAlbumin",    remove="removeAlbumin",    time="albumin_time",
         value="albumin",     var="albumins",    col="ALBUMIN")
  ), function(cfg) {
    meroRegisterAddRemove(input, output, session,
      input_add    = cfg$add,   input_remove = cfg$remove,
      input_time   = cfg$time,  input_value  = cfg$value,
      var_name     = cfg$var,   var_col      = cfg$col,
      rv           = rv,        time_format  = "%d/%m/%Y")
  })

  observeEvent(input$addTDM, {
    new_entry <- tibble(
      TIME = as.POSIXct(input$tdm_time, format = "%d/%m/%Y %H:%M"),
      DV   = input$tdm,
      DVID = "Cc"
    ) %>% distinct(TIME, .keep_all = TRUE)
    if (!any(rv$tdm$TIME == new_entry$TIME))
      rv$tdm <- bind_rows(rv$tdm, new_entry)
  })
  observeEvent(input$removeTDM, {
    if (nrow(rv$tdm) > 0) rv$tdm <- rv$tdm[-nrow(rv$tdm), ]
  })

  # ── Regimen handlers ─────────────────────────────────────────────────────────
  observeEvent(input$addRegimen, {
    new_reg <- tibble(
      START_TIME = as.POSIXct(input$regimen_start, format = "%d/%m/%Y %H:%M"),
      AMT        = as.numeric(input$regimen_dose),
      INTERVAL_H = as.numeric(input$regimen_interval),
      DUR_H      = input$regimen_dur,
      N_DOSES    = as.integer(input$regimen_n)
    )
    rv$regimens <- bind_rows(rv$regimens, new_reg) %>% arrange(START_TIME)
  })
  observeEvent(input$removeRegimen, {
    if (nrow(rv$regimens) > 0)
      rv$regimens <- rv$regimens[-nrow(rv$regimens), ]
  })

  output$regimenTable <- renderDT({
    tb <- rv$regimens %>%
      mutate(START_TIME = format(START_TIME, "%d/%m/%Y %H:%M"))
    datatable(tb, options = list(dom = "t"), rownames = FALSE)
  }, server = FALSE)

  # Expand regimens to individual dose rows
  expanded_doses <- reactive({
    # Typed empty table (not a bare tibble()), so the expanded-dose table and
    # anything that reads TIME/AMT/DUR still find their columns before the
    # first regimen is added.
    if (nrow(rv$regimens) == 0)
      return(tibble(TIME = as.POSIXct(character()), AMT = numeric(),
                    DUR = numeric(), ADDL = integer(), II = numeric()))
    purrr::map_dfr(seq_len(nrow(rv$regimens)), function(i) {
      r <- rv$regimens[i, ]
      times <- r$START_TIME + as.difftime(
        (seq_len(r$N_DOSES) - 1) * r$INTERVAL_H, units = "hours")
      tibble(TIME = times, AMT = r$AMT, DUR = r$DUR_H, ADDL = 0L, II = 0)
    }) %>% distinct(TIME, .keep_all = TRUE) %>% arrange(TIME)
  })

  output$expandedDoseTable <- renderDT({
    tb <- expanded_doses() %>%
      mutate(TIME = format(TIME, "%d/%m/%Y %H:%M"))
    datatable(tb, options = list(dom = "t", pageLength = 6), rownames = FALSE)
  }, server = FALSE)

  # ── Table outputs ────────────────────────────────────────────────────────────
  output$TableWT <- renderDT({
    datatable(rv$weights %>% mutate(TIME = format(TIME, "%d/%m/%Y")),
              options = list(dom = "t"), rownames = FALSE)
  }, server = FALSE)

  output$TableCreatinine <- renderDT({
    datatable(rv$creatinines %>% mutate(TIME = format(TIME, "%d/%m/%Y")),
              options = list(dom = "t"), rownames = FALSE)
  }, server = FALSE)

  output$TableAlbumin <- renderDT({
    datatable(rv$albumins %>% mutate(TIME = format(TIME, "%d/%m/%Y")),
              options = list(dom = "t"), rownames = FALSE)
  }, server = FALSE)

  output$TableTDM <- renderDT({
    datatable(rv$tdm %>% select(TIME, DV) %>%
                mutate(TIME = format(TIME, "%d/%m/%Y %H:%M")),
              options = list(dom = "t"), rownames = FALSE)
  }, server = FALSE)

  # ── Model selection based on patient type ────────────────────────────────────
  selected_model_names <- reactive({
    model_by_type[[input$patient_type]] %||%
      model_by_type[["General ICU"]]
  })

  # Rendered once, in a fixed order (the order of meropenem_models). The patient
  # type only changes which buttons are ticked, via the observer below; isolate()
  # keeps this renderUI from re-running (and reordering) on a type change.
  output$model_checkboxes <- renderUI({
    nms     <- isolate(selected_model_names())
    ordered <- names(meropenem_models)
    checkboxGroupButtons(
      inputId   = "model_selection",
      label     = NULL,
      selected  = nms,
      choices   = ordered,
      size      = "sm",
      direction = "vertical",
      justified = TRUE,
      checkIcon = list(yes = icon("ok", lib = "glyphicon"))
    )
  })

  # Update checkboxes when patient type changes
  observeEvent(input$patient_type, {
    updateCheckboxGroupButtons(session, "model_selection",
                               selected = selected_model_names())
  })

  # ── Which special covariates are required by the currently selected models ──
  needed_special_covs <- reactive({
    sel <- input$model_selection %||%
             model_by_type[[input$patient_type %||% "General ICU"]]
    models_sel <- meropenem_models[names(meropenem_models) %in% sel]
    unique(unlist(lapply(models_sel, function(m) m$covariates %||% character(0))))
  })

  # ── Dynamic special-covariate UI ─────────────────────────────────────────────
  output$special_covs_ui <- renderUI({
    covs <- needed_special_covs()
    needs <- function(grp) any(cov_to_group[[grp]] %in% covs)

    sections <- list()

    if (needs("sepsis") || needs("shock") || needs("aclf")) {
      sections$clinical <- tagList(
        h5("Clinical state"),
        fluidRow(
          if (needs("sepsis")) column(4, checkboxInput("flag_sepsis",
                          "Septic (uncheck = polytraumatized)", TRUE)),
          if (needs("shock"))  column(3, checkboxInput("flag_shock",  "Shock / haemodynamic",     FALSE)),
          if (needs("aclf"))   column(3, checkboxInput("flag_aclf",   "Acute-on-chronic LF (ACLF)", FALSE))
        )
      )
    }

    if (needs("clcrurine")) {
      sections$clcrurine <- tagList(
        h5("Measured creatinine clearance"),
        fluidRow(
          column(5, numericInput("clcr_urine",
                   "CLCR from 24-h urine (mL/min)", value = 0, min = 0)),
          column(7, helpText("Isla_2008 was built on measured CLCR = (Ucr x Vu)/(Pcr x t),",
                             "not a Cockcroft-Gault estimate. Leave at 0 for an anuric patient."))
        )
      )
    }

    if (needs("crrt")) {
      # Pre-tick for the CRRT patient type: the mixed-cohort models (An, Burger,
      # Kang) switch clearance branch on this flag, and a CRRT patient left
      # unticked would silently be treated as non-CRRT.
      on_crrt_type <- isTRUE(input$patient_type == "CRRT / CVVHDF")
      sections$crrt <- tagList(
        h5("CRRT / CVVHDF"),
        fluidRow(
          column(3, checkboxInput("flag_crrt", "Patient on CRRT", on_crrt_type)),
          column(3, numericInput("qfd", "Filter flow Qfd (L/h)", 2))
        ),
        if (on_crrt_type)
          helpText("Pre-ticked because the patient type is CRRT / CVVHDF;",
                   "untick only if this patient is off the filter.")
      )
    }

    if (needs("rrt") && !needs("crrt")) {
      sections$rrt <- tagList(
        h5("Renal replacement therapy"),
        fluidRow(
          column(3, checkboxInput("flag_rrt", "Patient on any RRT", FALSE))
        )
      )
    }

    if (needs("cvvh")) {
      sections$cvvh <- tagList(
        h5("CVVH parameters"),
        fluidRow(
          column(3, checkboxInput("flag_cvvh", "CVVH active",           FALSE)),
          column(3, numericInput("cvvh_qf",    "Ultrafiltration Qf (L/h)", 2)),
          column(3, numericInput("cvvh_sc",    "Sieving coefficient Sc",   0.9)),
          column(3, numericInput("cvvh_cf",    "Correction factor CF",     1))
        )
      )
    }

    if (needs("burns")) {
      sections$burns <- tagList(
        h5("Burns"),
        fluidRow(
          column(3, checkboxInput("flag_burn", "Burns patient", FALSE)),
          column(3, numericInput("tbsa", "TBSA (%)", 30))
        )
      )
    }

    if (needs("ecmo")) {
      sections$ecmo <- tagList(
        h5("ECMO"),
        fluidRow(column(4, numericInput("lpm", "ECMO flow rate (L/min)", 4)))
      )
    }

    if (needs("csf")) {
      sections$csf <- tagList(
        h5("CNS infection"),
        fluidRow(column(4, numericInput("il6_csf", "CSF IL-6 (ng/L)", 500)))
      )
    }

    if (needs("diur")) {
      sections$diur <- tagList(
        h5("Renal function"),
        fluidRow(column(4, numericInput("diur", "Urine output (mL/24h)", 1000)))
      )
    }

    if (needs("dialysis")) {
      # One modality, not two checkboxes: the model's clearance cascade treats
      # these as mutually exclusive (DIA_SC silently overrides DIA_C), so the
      # choice has to be single-valued.
      sections$dialysis <- tagList(
        h5("RRT modality"),
        fluidRow(
          column(6, radioButtons("dial_mode", NULL,
                     choices = c("Semi-continuous / SLED"          = "semi",
                                 "Continuous (CVVH/CVVHD/CVVHDF)"  = "cont",
                                 "None"                            = "none"),
                     selected = "semi")),
          column(6, helpText("Drives DIA_C / DIA_SC in OJeanson_2021.",
                             "Typical CL: semi-continuous 11.0 L/h,",
                             "continuous 5.8 L/h, none 1.3 L/h."))
        )
      )
    }

    if (needs("dialsess")) {
      # t_Dial is TIME-VARYING (hours elapsed within the current session), so it
      # is derived from the session schedule rather than entered as a constant.
      sections$dialsess <- tagList(
        h5("Dialysis session schedule"),
        fluidRow(
          column(4, airDatepickerInput("dial_first_start", "First session start",
                                       value = Sys.time(), timepicker = TRUE,
                                       timepickerOpts = timepickerOptions(
                                         hoursStep = 1, minutesStep = 30),
                                       width = "100%")),
          column(2, numericInput("dial_dur",      "Length (h)",    8, min = 0)),
          column(2, numericInput("dial_interval", "Every (h)",    24, min = 1)),
          column(2, numericInput("dial_n",        "No. sessions",  3, min = 0))
        ),
        helpText("t_Dial = hours elapsed since the start of the session in progress,",
                 "0 between sessions.")
      )
    }

    if (needs("comorbid")) {
      sections$comorbid <- tagList(
        h5("Lab values / comorbidities"),
        fluidRow(
          column(3, numericInput("wbc",    "WBC (×10⁹/L)",           10)),
          column(3, checkboxInput("flag_hta", "Hypertension",          FALSE)),
          column(3, checkboxInput("flag_van", "Concomitant vancomycin",FALSE)),
          column(3, checkboxInput("flag_col", "Concomitant colistin",  FALSE))
        )
      )
    }

    if (length(sections) == 0) return(NULL)
    tagList(hr(), h4("Additional covariates"), do.call(tagList, sections))
  })

  active_models <- reactive({
    message(format(Sys.time(), "[%H:%M:%S]"), " active_models: reading input$model_selection...")
    selection <- input$model_selection
    # renderUI populates model_selection asynchronously; fall back to the
    # patient-type default when the input hasn't initialised yet
    if (is.null(selection) || length(selection) == 0) {
      message(format(Sys.time(), "[%H:%M:%S]"), " active_models: input NULL, using patient-type default")
      selection <- model_by_type[[input$patient_type]] %||% model_by_type[["General ICU"]]
    }
    message(format(Sys.time(), "[%H:%M:%S]"), " active_models: selection = ",
            paste(selection, collapse = ", "))
    result <- meropenem_models[names(meropenem_models) %in% selection]
    message(format(Sys.time(), "[%H:%M:%S]"), " active_models: OK — ", length(result), " models")
    result
  })

  # ── Reset targets ────────────────────────────────────────────────────────────
  observeEvent(input$reset_target, {
    updateNumericInput(session, "target_mic",     value = 2)
    updateNumericInput(session, "mic_multiplier", value = 1)
    updateNumericInput(session, "target_pct",     value = 40)
    updateNumericInput(session, "protein_binding",value = 2)
  })

  # ── Patient data reactive ────────────────────────────────────────────────────
  patient_data <- reactive({
    message(format(Sys.time(), "[%H:%M:%S]"), " patient_data: START")
    age    <- input$age
    gender <- input$gender
    height <- input$height

    ibw <- calculate_ibw(height, gender)

    pt <- input$patient_type

    # CL_CVVH = Qf × Sc × CF (pre-calculated extracorporeal clearance)
    cl_cvvh_val <- if (!is.null(input$cvvh_qf) && isTRUE(input$flag_cvvh))
                     input$cvvh_qf * (input$cvvh_sc %||% 0.9) * (input$cvvh_cf %||% 1)
                   else 0

    message(format(Sys.time(), "[%H:%M:%S]"), " patient_data: building cov_rows (rowwise)...")
    cov_rows <- bind_rows(rv$weights, rv$creatinines, rv$albumins) %>%
      mutate(EVID = 1, DV = as.numeric(NA)) %>%
      arrange(TIME) %>%
      fill(WT, CREATININE, ALBUMIN, .direction = "downup") %>%
      distinct() %>%
      rowwise() %>%
      mutate(
        TBW             = WT,
        IBW             = round(ibw, 1),
        LBM             = round(calculate_lbm(WT, height, gender), 1),
        CLCR_TBW        = round(calculate_clcr(age, WT,  CREATININE, gender)),
        CLCR_CG         = CLCR_TBW,
        CLCR_CG_IBW     = round(calculate_clcr(age, ibw, CREATININE, gender)),
        eGFR_CKD_EPI    = round(calculate_egfr_ckd_epi(age, CREATININE, gender)),
        eGFR_MDRD       = round(calculate_egfr_mdrd(age, CREATININE, gender)),
        CREA_micromol_l = round(CREATININE * 88.42),
        ALB             = ALBUMIN,
        AGE             = age
      ) %>%
      ungroup() %>%
      mutate(
        # Binary flags — read from explicit checkboxes (not inferred from patient type)
        CRRT    = as.integer(isTRUE(input$flag_crrt)),
        RRT     = as.integer(isTRUE(input$flag_crrt) | isTRUE(input$flag_rrt)),
        CVVH    = as.integer(isTRUE(input$flag_cvvh)),
        ACLF    = as.integer(isTRUE(input$flag_aclf)),
        SEPSIS  = as.integer(isTRUE(input$flag_sepsis)),
        shock   = as.integer(isTRUE(input$flag_shock)),
        BURN    = as.integer(isTRUE(input$flag_burn)),
        HTA     = as.integer(isTRUE(input$flag_hta)),
        VAN     = as.integer(isTRUE(input$flag_van)),
        COL     = as.integer(isTRUE(input$flag_col)),
        RFS     = as.integer(eGFR_MDRD >= 120),
        # Mutually exclusive by construction — see the dial_mode radio above.
        DIA_C   = as.integer((input$dial_mode %||% "none") == "cont"),
        DIA_SC  = as.integer((input$dial_mode %||% "none") == "semi"),
        Qfd     = input$qfd          %||% 0,
        CLCR_urine = input$clcr_urine %||% 0,   # measured 24-h urinary CLCR
        LPM     = input$lpm          %||% 0,
        TBSA    = input$tbsa         %||% 0,
        CL_CVVH = cl_cvvh_val,
        IL6_CSF = input$il6_csf      %||% 500,
        WBC     = input$wbc          %||% 10,
        DIUR    = input$diur         %||% 1000    # single unified input
        # t_Dial is NOT set here: it is time-varying and computed per time point
        # in make_map_data() from the session schedule.
      )
    message(format(Sys.time(), "[%H:%M:%S]"), " patient_data: cov_rows OK — ", nrow(cov_rows), " rows")

    doses    <- expanded_doses()
    tdm_data <- rv$tdm %>% mutate(EVID = 0)
    message(format(Sys.time(), "[%H:%M:%S]"), " patient_data: doses = ", nrow(doses),
            ", tdm_data = ", nrow(tdm_data))

    if (nrow(doses) == 0) return(list(absolute = cov_rows))

    first_time <- min(doses$TIME)

    # ── Dialysis session schedule -> t_Dial(t) ────────────────────────────────
    # Westermann_2021 needs hours elapsed since the START of the session in
    # progress at each time point, and 0 whenever no session is running.
    dial_starts <- local({
      st <- input$dial_first_start
      n  <- as.integer(input$dial_n %||% 0)
      iv <- as.numeric(input$dial_interval %||% 24)
      if (is.null(st) || is.na(n) || n < 1 || !is.finite(iv)) return(numeric(0))
      as.numeric(difftime(st, first_time, units = "hours")) + (seq_len(n) - 1L) * iv
    })
    dial_dur <- as.numeric(input$dial_dur %||% 0)

    t_dial_at <- function(t) {
      out <- rep(0, length(t))
      if (!length(dial_starts) || !is.finite(dial_dur) || dial_dur <= 0) return(out)
      for (s in dial_starts) {
        elapsed <- t - s
        on      <- !is.na(elapsed) & elapsed >= 0 & elapsed < dial_dur
        out[on] <- pmax(out[on], elapsed[on])
      }
      out
    }

    to_relative <- function(tbl) {
      tbl %>%
        mutate(TIME = round(as.numeric(difftime(TIME, first_time, units = "hours")), 1))
    }

    cov_rel  <- to_relative(cov_rows)
    dose_rel <- to_relative(doses)
    tdm_rel  <- to_relative(tdm_data)

    last_dose_rel   <- max(dose_rel$TIME)
    last_interval_h <- if (nrow(rv$regimens) > 0)
                         tail(rv$regimens$INTERVAL_H, 1)
                       else 8

    time_seq_fit  <- sort(unique(c(dose_rel$TIME,
                                   seq(0, last_dose_rel + 48, by = 1))))
    time_seq_pred <- sort(unique(c(dose_rel$TIME,
                                   seq(0, last_dose_rel + last_interval_h, by = 1))))
    message(format(Sys.time(), "[%H:%M:%S]"), " patient_data: last_dose_rel = ", last_dose_rel,
            " h | time_seq_fit length = ", length(time_seq_fit),
            " | time_seq_pred length = ", length(time_seq_pred))

    make_map_data <- function(time_seq) {
      bind_rows(cov_rel, dose_rel, tdm_rel) %>%
        filter(!is.na(TIME)) %>%
        complete(TIME = time_seq) %>%
        arrange(TIME) %>%
        fill(TBW, WT, IBW, LBM, CLCR_TBW, CLCR_CG, CLCR_CG_IBW, CLCR_urine,
             eGFR_CKD_EPI, eGFR_MDRD, CREA_micromol_l,
             ALB, ALBUMIN, CREATININE,
             CRRT, RRT, CVVH, ACLF, SEPSIS, shock, BURN, HTA, VAN, COL,
             RFS, DIA_C, DIA_SC, Qfd, LPM, TBSA, CL_CVVH, IL6_CSF, WBC,
             DIUR, AGE, .direction = "downup") %>%
        mutate(
          t_Dial = t_dial_at(TIME),
          AMT  = if_else(is.na(AMT),  0, AMT),
          DUR  = if_else(is.na(DUR),  0, DUR),
          EVID = if_else(is.na(EVID), 1, EVID)
        ) %>%
        filter(TIME >= 0) %>%
        # Ensure dose rows sort before observations at the same time, then
        # compute OCC. Required by posologyr for models with pi_matrix (IOV).
        #
        # An occasion is a MONITORED dosing interval, not simply a dose: the IOV
        # variance was estimated per sampled occasion (Ehmann_2019, Table 2 note g:
        # "Occasion was defined as monitored meropenem infusion, i.e. in total six
        # occasions"). Opening a new occasion at every dose applies that variance
        # far more often than estimated, which inflates the simulated / SIR bands.
        # Intervals with no TDM sample therefore stay in the preceding occasion.
        arrange(TIME, desc(AMT)) %>%
        mutate(.interval = cumsum(EVID == 1 & AMT > 0)) %>%
        group_by(.interval) %>%
        mutate(.sampled = any(EVID == 0 & !is.na(DV))) %>%
        ungroup() %>%
        mutate(
          OCC = pmax(cumsum(EVID == 1 & AMT > 0 & .sampled), 1L),
          ID  = 1L          # required by posologyr for IOV (pi_matrix) models
        ) %>%
        select(-.interval, -.sampled)
    }

    message(format(Sys.time(), "[%H:%M:%S]"), " patient_data: building pmap_fit...")
    pmap_fit <- make_map_data(time_seq_fit)
    message(format(Sys.time(), "[%H:%M:%S]"), " patient_data: pmap_fit OK — ", nrow(pmap_fit), " rows")

    message(format(Sys.time(), "[%H:%M:%S]"), " patient_data: building pmap_pred...")
    pmap_pred <- make_map_data(time_seq_pred)
    message(format(Sys.time(), "[%H:%M:%S]"), " patient_data: pmap_pred OK — ", nrow(pmap_pred), " rows")

    message(format(Sys.time(), "[%H:%M:%S]"), " patient_data: DONE")
    list(
      absolute           = cov_rows,
      first_dose_time    = first_time,
      last_dose_rel      = last_dose_rel,
      last_interval_h    = last_interval_h,
      dose_times_rel     = dose_rel$TIME,
      dose_intervals     = dose_rel %>% select(TIME, DUR),
      patient_map_fit    = pmap_fit,
      patient_map_pred   = pmap_pred
    )
  })

  # ── Regimen interval (used for %T>MIC) ───────────────────────────────────────
  median_interval <- reactive({
    if (nrow(rv$regimens) == 0) return(8)
    median(rv$regimens$INTERVAL_H)
  })

  # ── Core calculation ─────────────────────────────────────────────────────────
  observeEvent(input$calculate_button, {
    shinybusy::show_modal_spinner(text = "Preparing patient data…")
    # on.exit: the spinner is removed even if core_function() stops with an error
    on.exit(shinybusy::remove_modal_spinner(), add = TRUE)
    core_function()
  })

  # Timestamped console logger — visible in RStudio console in real-time
  msg <- function(...) message(format(Sys.time(), "[%H:%M:%S]"), " ", ...)

  # Progress shown to the user: logs to the console AND replaces the text under
  # the modal spinner. Custom messages are sent at once, so the text changes
  # while core_function() is still running.
  status <- function(...) {
    txt <- paste0(...)
    msg(txt)
    shinybusy::update_modal_spinner(text = txt)
  }

  core_function <- function() {
    set.seed(123)

    msg("=== core_function START ===")

    msg("Isolating expanded_doses()...")
    doses <- isolate(expanded_doses())
    msg("expanded_doses() OK — ", nrow(doses), " rows")

    msg("Isolating active_models()...")
    model_list       <- isolate(active_models())
    model_list_names <- as.list(names(model_list))
    msg("active_models() OK — ", length(model_list), " models")

    msg("Isolating rv$tdm...")
    tdm <- isolate(rv$tdm)
    msg("rv$tdm OK — ", nrow(tdm), " rows")

    msg("Isolating patient_data()...")
    pd <- isolate(patient_data())
    msg("patient_data() OK")

    msg("Isolating scalar inputs...")
    free_frac    <- 1 - (isolate(input$protein_binding) / 100)
    target_mic   <- isolate(input$target_mic)
    mic_mult     <- isolate(input$mic_multiplier)
    target_pct   <- isolate(input$target_pct)
    tau          <- isolate(median_interval())
    first_time      <- pd$first_dose_time
    last_dose_r     <- pd$last_dose_rel
    last_interval_h <- pd$last_interval_h
    dose_times_r    <- pd$dose_times_rel

    msg("Inputs ready. Doses: ", nrow(doses),
        " | TDM points: ", nrow(tdm),
        " | Models selected: ", length(model_list), " (",
        paste(names(model_list), collapse = ", "), ")")

    if (nrow(doses) == 0)
      return(shinyalert("Error", "No doses entered.", type = "error"))
    if (nrow(rv$weights) == 0)
      return(shinyalert("Error", "No weight data entered.", type = "error"))
    if (nrow(rv$creatinines) == 0)
      return(shinyalert("Error", "No creatinine data entered.", type = "error"))
    if (nrow(tdm) == 0)
      return(shinyalert("Error", "No TDM data entered.", type = "error"))
    if (length(model_list) == 0)
      return(shinyalert("Error", "No models selected.", type = "error"))
    if (nrow(tdm) > 0 && min(tdm$TIME) < min(doses$TIME))
      return(shinyalert("Error", "TDM is before the first dose.", type = "error"))

    pmap_fit  <- pd$patient_map_fit
    pmap_pred <- pd$patient_map_pred
    msg("Patient data assembled. pmap_fit rows: ", nrow(pmap_fit),
        " | pmap_pred rows: ", nrow(pmap_pred))

    # Add IOV (KAPPA_*) columns required by models with pi_matrix.
    # posologyr expects these columns in the data; initialise to 0 so it
    # estimates them from the pi_matrix rather than warning about all-NA values.
    iov_cols <- unique(unlist(lapply(model_list, function(m) {
      if (!is.null(m$pi_matrix)) rownames(m$pi_matrix) else NULL
    })))
    for (kappa in iov_cols) {
      if (!kappa %in% names(pmap_fit))  pmap_fit[[kappa]]  <- 0
      if (!kappa %in% names(pmap_pred)) pmap_pred[[kappa]] <- 0
    }
    if (length(iov_cols) > 0)
      msg("IOV columns initialised to 0: ", paste(iov_cols, collapse = ", "))

    # ── MAP for all models ────────────────────────────────────────────────────
    m_out      <- list()
    eta_list   <- list()   # IIV ETAs per model — used for dose recommendation
    inits_list <- list()   # compartment amounts at last_dose_r — starting point for recommendation
    for (i in seq_along(model_list)) {
      nm <- model_list_names[[i]]
      status("Fitting model ", i, " of ", length(model_list), ": ", nm, "…")
      withCallingHandlers(
        tryCatch({
          mi <- poso_estim_map(pmap_fit, model_list[[i]],
                               return_model = TRUE, return_ofv = TRUE)
          msg("MAP [", i, "/", length(model_list), "] DONE:  ", nm,
              " | OFV = ", round(mi$ofv, 2))
          dt <- data.table::data.table(mi$model)
          m_out[[i]] <- cbind(
            dt[, .(time, Cc, AUC)],
            ofv        = mi$ofv,
            LL         = exp(-0.5 * mi$ofv),
            model_name = nm,
            model_number = i
          )
          # Save IIV ETAs only (exclude KAPPA_* occasion-level effects)
          eta_list[[nm]] <- mi$eta[!grepl("^KAPPA_", names(mi$eta))]

          # Save compartment amounts at last_dose_r as starting conditions for
          # the dose recommendation (Option B: start from current patient state)
          tryCatch({
            state_vars <- rxode2::rxModelVars(model_list[[i]]$ppk_model)$state
            model_df   <- as.data.frame(mi$model)
            avail      <- state_vars[state_vars %in% names(model_df)]
            idx        <- which.min(abs(model_df$time - last_dose_r))
            last_state <- setNames(as.numeric(model_df[idx, avail]), avail)
            last_state[grepl("(?i)^AUC", names(last_state))] <- 0  # reset AUC to 0
            inits_list[[nm]] <- last_state
          }, error = function(e) NULL)
        }, error = function(e) {
          msg("MAP [", i, "/", length(model_list), "] ERROR: ", nm, " — ", conditionMessage(e))
          NULL
        }),
        # Suppress cosmetic posologyr warnings about KAPPA_* initialisation.
        # These arise because posologyr initialises IOV parameters from the
        # pi_matrix prior; they do not affect the MAP estimates.
        warning = function(w) {
          if (grepl("has only 'NA' values", conditionMessage(w)))
            invokeRestart("muffleWarning")
        }
      )
    }

    msg("MAP loop finished. Successful models: ",
        sum(!sapply(m_out, is.null)), "/", length(model_list))

    m_out <- Filter(Negate(is.null), m_out)
    if (length(m_out) == 0)
      return(shinyalert("Error", "All models failed. Check covariates.", type = "error"))

    status("Weighting ", length(m_out), " fitted models and selecting the best one…")
    m_dt <- data.table::as.data.table(do.call(rbind, m_out))
    m_dt[, weight := LL / sum(unique(LL))]
    m_dt[, MoA_Cc  := sum(Cc * weight), by = time]
    m_dt[, MoA_AUC := sum(AUC * weight), by = time]

    prova <- m_dt %>%
      select(time, Cc = MoA_Cc, AUC = MoA_AUC) %>%
      distinct()

    # ── Metrics + best model ──────────────────────────────────────────────────
    msg("Computing metrics and selecting best model...")
    data_metrics <- m_dt %>%
      left_join(pmap_fit %>% select(Cc_observed = DV, time = TIME),
                by = "time", relationship = "many-to-many") %>%
      filter(!is.na(Cc_observed)) %>%
      split(f = .$model_name)

    metrics_summary <- imap_dfr(data_metrics, calculate_metrics)
    best_model <- metrics_summary %>%
      filter(weight == max(weight)) %>% pull(model_name) %>% unique() %>% head(1)
    msg("Best model: ", best_model)

    # ── Weights bar ───────────────────────────────────────────────────────────
    p_weights <- plot_ly(
      data = metrics_summary,
      x = ~"Weight", y = ~weight, color = ~model_name,
      colors = "Set2", type = "bar",
      hoverinfo = "text", showlegend = FALSE,
      text = ~paste(model_name, ":", round(weight, 2))
    ) %>% layout(
      barmode = "stack",
      yaxis   = list(title = "", range = c(0, 1.01), side = "right"),
      xaxis   = list(title = ""),
      showlegend = FALSE
    )

    # ── SIR for best model ────────────────────────────────────────────────────
    status("Computing the 90% prediction interval for the best model (", best_model, ")…")
    msg("SIR START: ", best_model,
        " (n_sample = 1000, n_resample = 100, pred horizon = ",
        round(last_dose_r + last_interval_h), " h)")
    quantiles_map <- tryCatch({
      sir_map <- poso_estim_sir(pmap_fit, model_list[[best_model]],
                                n_sample = 1e3, n_resample = 1e2)
      msg("SIR sampling done. Building event table...")
      et <- rxode2::as.et(pmap_pred)
      et$add_sampling(seq(0, last_dose_r + last_interval_h, by = 1))
      msg("poso_replace_et START...")
      ci_map <- poso_replace_et(sir_map$model, model_list[[best_model]], et,
                                 interpolation = "locf")
      msg("poso_replace_et DONE. Rows: ", nrow(ci_map))
      ci_map %>%
        group_by(time) %>%
        summarise(
          lower90 = quantile(Cc, 0.05, na.rm = TRUE),
          upper90 = quantile(Cc, 0.95, na.rm = TRUE),
          .groups = "drop"
        )
    }, error = function(e) {
      msg("SIR ERROR (", best_model, "): ", conditionMessage(e),
          " — plot will show MAP only, no CI ribbon")
      NULL
    })
    msg("Quantiles: ", if (is.null(quantiles_map)) "unavailable (SIR failed)" else "computed")

    # ── Build plot data ───────────────────────────────────────────────────────
    status("Building concentration and model-averaging plots…")
    result <- m_dt %>% filter(model_name == best_model)

    data_plot <- result %>%
      filter(time <= last_dose_r + last_interval_h) %>%
      mutate(Time = first_time + as.difftime(time, units = "hours"),
             Cc   = round(Cc, 2))

    data_plot_map <- if (!is.null(quantiles_map))
      quantiles_map %>%
        filter(time <= max(data_plot$time)) %>%
        mutate(Time = first_time + as.difftime(time, units = "hours"))
    else
      NULL

    data_plot_dv <- pmap_fit %>%
      select(value = DV, time = TIME) %>%
      filter(!is.na(value)) %>%
      mutate(Time = first_time + as.difftime(time, units = "hours"))

    # Single best-model plot
    plot_best <- plot_ly() %>%
      add_lines(data = data_plot, x = ~Time, y = ~Cc,
                name = "Concentration", line = list(color = "blue"),
                hoverinfo = "text",
                text = ~paste("Date:", format(Time, "%b %d %H:%M"),
                              "<br>Estimated:", Cc))

    if (!is.null(quantiles_map)) {
      plot_best <- plot_best %>%
        add_ribbons(data = data_plot_map %>%
                      mutate(lower90 = round(lower90, 2),
                             upper90 = round(upper90, 2)),
                    x = ~Time,
                    ymin = ~lower90, ymax = ~upper90,
                    name = "90% PI",
                    line = list(color = "rgba(0,0,255,0.3)"),
                    fillcolor = "rgba(0,0,255,0.3)",
                    hoverinfo = "text",
                    text = ~paste("90% PI:", lower90, "–", upper90, "mg/L"))
    }

    plot_best <- plot_best %>%
      add_markers(data = data_plot_dv, x = ~Time, y = ~value,
                  name = "TDM",
                  marker = list(size = 10, color = "orange"),
                  hoverinfo = "text",
                  text = ~paste("Measured:", value)) %>%
      layout(
        title  = list(text = paste0("Best model: ", best_model,
                                    if (is.null(quantiles_map)) " (no CI — SIR failed)" else "")),
        yaxis  = list(title = "Concentration (mg/L)"),
        xaxis  = list(title = "", tickformat = "%b %d"),
        hovermode = "x unified",
        legend = list(orientation = "h", x = 0.5, y = -0.2,
                      xanchor = "center", yanchor = "bottom")
      )

    # Model-averaging plot
    data_moa <- m_dt %>%
      filter(time <= last_dose_r + last_interval_h) %>%
      mutate(Time     = first_time + as.difftime(time, units = "hours"),
             MoA_Cc   = round(MoA_Cc, 2),
             Cc       = round(Cc, 2))

    plot_moa <- plot_ly() %>%
      add_lines(data = data_moa, x = ~Time, y = ~Cc,
                color = ~model_name, name = ~model_name,
                line = list(width = 1.5),
                hoverinfo = "text",
                text = ~paste("Date:", format(Time, "%b %d %H:%M"),
                              "<br>Cc:", Cc, "<br>Model:", model_name)) %>%
      add_lines(data = data_moa %>% distinct(Time, MoA_Cc),
                x = ~Time, y = ~MoA_Cc, name = "Model Average",
                line = list(width = 3, color = "black"),
                hoverinfo = "text",
                text = ~paste("Date:", format(Time, "%b %d %H:%M"),
                              "<br>MoA:", MoA_Cc)) %>%
      add_markers(data = data_plot_dv, x = ~Time, y = ~value,
                  name = "TDM", marker = list(size = 10, color = "orange")) %>%
      layout(
        title  = list(text = "Model averaging"),
        yaxis  = list(title = "Concentration (mg/L)"),
        xaxis  = list(title = "", tickformat = "%b %d"),
        hovermode = "x unified",
        legend = list(orientation = "h", x = 0.5, y = -0.2,
                      xanchor = "center", yanchor = "bottom")
      )

    combined_plot <- subplot(plot_moa, p_weights,
                             widths = c(0.75, 0.25), margin = 0.02,
                             titleX = TRUE, titleY = TRUE) %>%
      layout(showlegend = TRUE,
             legend = list(orientation = "h", x = 0.5, y = -0.2,
                           xanchor = "center", yanchor = "bottom"))

    # ── %T>MIC calculation ────────────────────────────────────────────────────
    # Cc is TOTAL concentration; the target is on FREE drug (fu * Cc > k * MIC),
    # so the equivalent total-concentration threshold is k * MIC / fu.
    threshold <- mic_mult * target_mic / free_frac

    # %fT is computed on an even 0.1 h grid interpolated from the
    # model-averaged profile (prova). Averaging prova's own rows instead would
    # be biased: its grid is hourly PLUS extra rows at TDM and dose times, so an
    # interval holding a TDM sample gets extra weight near that sample.
    # Grid points sit at the middle of each 0.1 h step so every step counts
    # for the same length of time.
    #
    # Interpolation is log-linear between two positive points (exact for an
    # exponential decline; linear interpolation over-states the time above the
    # threshold on the convex decay curve), and linear where a point is 0
    # (before the first dose).
    grid_step  <- 0.1
    prova_s    <- prova %>% group_by(time) %>% summarise(Cc = mean(Cc), .groups = "drop") %>%
      arrange(time)
    dose_t     <- sort(unique(dose_times_r))
    to_posix   <- function(h) first_time + as.difftime(h, units = "hours")

    interp_cc <- function(x, y, xout) {
      lin <- approx(x, y, xout = xout)$y
      pos <- y > 0
      if (sum(pos) < 2) return(lin)
      lg  <- exp(approx(x[pos], log(y[pos]), xout = xout)$y)
      i   <- findInterval(xout, x)                       # left neighbour
      ok  <- i >= 1 & i < length(x) &
             y[pmax(i, 1)] > 0 & y[pmin(i + 1, length(x))] > 0
      ifelse(ok & !is.na(lg), lg, lin)
    }

    tmic_data <- purrr::map_dfr(seq_along(dose_t), function(i) {
      t_start <- dose_t[i]
      # The last interval uses the LAST regimen's interval, not the median of
      # all regimens, so a change of interval is reflected in the latest bar.
      t_end   <- if (i < length(dose_t)) dose_t[i + 1]
                 else t_start + last_interval_h
      tt <- seq(t_start + grid_step / 2, t_end, by = grid_step)
      tt <- tt[tt <= max(prova_s$time)]
      if (length(tt) < 2) return(NULL)
      cc <- interp_cc(prova_s$time, prova_s$Cc, tt)
      tibble(
        dose_num = i,
        Time     = to_posix(t_start),
        Time_end = to_posix(t_end),
        Time_mid = to_posix((t_start + t_end) / 2),
        width_ms = (t_end - t_start) * 3600 * 1000,   # plotly date-axis bar width
        pct_tmic = mean(cc > threshold) * 100
      )
    })

    tmic_title <- paste0("fT>", mic_mult, "×MIC (", round(threshold, 2),
                         " mg/L total) per dosing interval, model-averaged profile")

    plot_tmic <- if (nrow(tmic_data) == 0) {
      plotly_empty(type = "scatter", mode = "markers") %>%
        layout(title = list(text = paste0(tmic_title,
                                          "<br><sub>No dosing interval long enough to evaluate</sub>")))
    } else {
      # Each bar spans its dosing interval (centred on the midpoint, width =
      # interval length); the target is a dashed line across the whole plot.
      # (width goes to add_bars: in plot_ly() it would set the widget width)
      plot_ly(data = tmic_data) %>%
        add_bars(x = ~Time_mid, y = ~pct_tmic, width = ~width_ms,
              marker = list(color = ~ifelse(pct_tmic >= target_pct, "steelblue", "tomato"),
                            line  = list(color = "white", width = 1)),
              hoverinfo = "text",
              text = ~paste0("Interval: ", format(Time, "%b %d %H:%M"), " – ",
                             format(Time_end, "%b %d %H:%M"),
                             "<br>%fT>xMIC: ", round(pct_tmic, 1), "%"),
              textposition = "none") %>%
        layout(
          title  = list(text = tmic_title),
          yaxis  = list(title = "%fT>xMIC", range = c(0, 105)),
          xaxis  = list(title = "", type = "date", tickformat = "%b %d\n%H:%M"),
          shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                             y0 = target_pct, y1 = target_pct,
                             line = list(color = "black", dash = "dash"))),
          annotations = list(list(xref = "paper", x = 1, y = target_pct,
                                  text = paste0("Target ", target_pct, "%"),
                                  showarrow = FALSE, xanchor = "right",
                                  yanchor = "bottom", font = list(size = 11))),
          showlegend = FALSE
        )
    }

    last_tmic <- if (nrow(tmic_data) > 0) tail(tmic_data, 1) else NULL

    # ── Dose recommendation ───────────────────────────────────────────────────
    #
    # Pipeline, in order:
    #   cov_vals          most recent covariate row for this patient
    #   params_per_model  theta + MAP-estimated ETAs + cov_vals, one vector per model
    #   sim_tmic_ss()     forward-simulate ONE candidate regimen -> %fT>threshold
    #   dose_search()     smallest dose whose %fT>threshold meets the target
    #   strategies loop   repeat the search over infusion duration x interval
    #
    # The target itself is `target_pct` % of the interval spent above
    # `threshold` = mic_mult * target_mic / free_frac (total-concentration
    # equivalent of the free-drug target), all set on the Targets tab.
    status("Preparing dose recommendations…")

    # Most-recent covariate values for forward simulation.
    # tail(1) takes the LAST row of the fitted grid, i.e. the patient's current
    # state: recommendations are made for the covariates as they are now, not as
    # they were at the first dose. Bookkeeping columns are dropped because
    # rxSolve() would otherwise treat them as model parameters; KAPPA_* in
    # particular must go, so the forward simulation carries no IOV draw (the
    # recommendation is for a typical future occasion, not a resampled one).
    kappa_drop <- grep("^KAPPA_", names(pmap_fit), value = TRUE)
    cov_vals <- pmap_fit %>%
      tail(1) %>%
      select(-any_of(c("TIME","AMT","DUR","EVID","DV","DVID",
                        "OCC","ID","ADDL","II", kappa_drop))) %>%
      select(where(is.numeric)) %>%
      unlist(use.names = TRUE)

    # Per-model parameter vectors: theta + MAP ETAs + patient covariates.
    # eta_list holds the individual ETAs from the MAP fit, so each model predicts
    # from ITS OWN individualised parameters. A model whose MAP fit failed has a
    # NULL eta and is skipped here, which propagates as NULL through dose_search().
    params_per_model <- setNames(
      lapply(names(model_list), function(nm) {
        eta <- eta_list[[nm]]
        if (is.null(eta)) return(NULL)
        # IOV models: pass every KAPPA_* explicitly as 0 (typical future
        # occasion). Without this the forward simulation would rely on how
        # rxSolve() treats a parameter that is used but never supplied.
        kappa0 <- if (!is.null(model_list[[nm]]$pi_matrix)) {
          k <- rownames(model_list[[nm]]$pi_matrix)
          setNames(rep(0, length(k)), k)
        }
        c(model_list[[nm]]$theta, eta, kappa0, cov_vals)
      }),
      names(model_list)
    )

    # Simulate %fT>threshold for ONE candidate regimen.
    #
    # inits = compartment amounts carried over from the MAP fit at last_dose_r, so
    # the simulation starts from the drug already in the patient rather than from
    # an empty body. That makes the first intervals realistic, but it also means
    # this is NOT a true steady-state calculation despite the "_ss" name: it
    # simulates 48 h forward and reads the LAST interval, which approximates
    # steady state only if 48 h covers enough half-lives. In renal failure or on
    # CRRT (long effective half-life) the last interval may still be accumulating,
    # so %fT>threshold is then read off a not-yet-converged profile.
    #
    # CAVEAT - grid resolution. Sampling is hourly, so %fT>threshold is
    # mean(Cc > threshold) over exactly `interval_h` points and can only take
    # multiples of 100/interval_h:
    #     q8h  ->  8 points -> 12.5 % steps  (0, 12.5, 25, 37.5, 50, ...)
    #     q12h -> 12 points ->  8.3 % steps
    #     q24h -> 24 points ->  4.2 % steps
    # The coarse grid also biases the value DOWNWARD (a 0.5 h infusion at q8h
    # reads 62.5 % on the hourly grid vs 71.0 % on a 0.01 h grid), which can push
    # dose_search() one 250 mg step higher than necessary when the true value sits
    # just below the target. Lower `by =` to tighten this, at a proportional cost
    # in solver time (dose_search calls this once per candidate dose).
    sim_tmic_ss <- function(ppk_model, params_all, dose_mg, interval_h, dur_h,
                             inits = NULL) {
      n <- as.integer(ceiling(48 / interval_h))  # 2 days regardless of interval
      et <- rxode2::et(amt = dose_mg, ii = interval_h, addl = n - 1L, dur = dur_h) %>%
        rxode2::add.sampling(seq(0, n * interval_h, by = 1))
      sim <- tryCatch(
        suppressWarnings(as.data.frame(
          rxode2::rxSolve(ppk_model, params = params_all, events = et,
                          inits = inits)
        )),
        error = function(e) NULL
      )
      if (is.null(sim) || !"Cc" %in% names(sim)) return(NA_real_)
      t0   <- (n - 1L) * interval_h
      last <- sim[sim$time >= t0 & sim$time < t0 + interval_h, , drop = FALSE]
      if (nrow(last) == 0L) return(NA_real_)
      mean(last$Cc > threshold, na.rm = TRUE) * 100
    }

    # Smallest dose meeting the target, scanned in 250 mg steps.
    #
    # Linear ascending scan that returns on the FIRST dose reaching target_pct.
    # This is only valid because %fT>threshold is monotone increasing in dose,
    # which holds for these linear (first-order) models - it would NOT hold for a
    # saturable model. The scan is cheap (<= 8 candidates: max_single is capped so
    # that dose x doses-per-day stays under daily_limit), so a bisection would buy
    # little.
    #
    # Returns list(dose, max_pct):
    #   target reached -> dose = first qualifying dose, max_pct = its %fT
    #   never reached  -> dose = NA, max_pct = best % seen, so the caller can show
    #                     how far off the ceiling regimen was rather than a bare NA.
    #   no simulation succeeded (or MAP fit failed) -> dose = NA, max_pct = NA,
    #                     so the caller can tell "unreachable" from "failed".
    daily_limit <- 6000
    dose_step   <- 250
    max_single_dose <- function(interval_h)
      max(dose_step, floor(daily_limit / (24 / interval_h) / dose_step) * dose_step)

    dose_search <- function(nm, interval_h, dur_h) {
      p <- params_per_model[[nm]]
      if (is.null(p)) return(list(dose = NA_real_, max_pct = NA_real_))
      ppk        <- model_list[[nm]]$ppk_model
      inits      <- inits_list[[nm]]   # NULL is fine — rxSolve uses model defaults
      doses      <- seq(dose_step, max_single_dose(interval_h), by = dose_step)
      best_pct   <- NA_real_
      for (d in doses) {
        pct <- sim_tmic_ss(ppk, p, d, interval_h, dur_h, inits = inits)
        if (!is.na(pct)) best_pct <- max(best_pct, pct, na.rm = TRUE)
        if (!is.na(pct) && pct >= target_pct)
          return(list(dose = d, max_pct = round(pct, 1)))
      }
      list(dose = NA_real_, max_pct = round(best_pct, 1))
    }

    # Model weights for the averaged recommendation, aligned by name to
    # model_list order. Models whose fit failed carry NA and are dropped below.
    w_named <- setNames(
      metrics_summary$weight[match(names(model_list), metrics_summary$model_name)],
      names(model_list)
    )

    # Infusion strategies: the grid of regimens offered to the clinician.
    # dur = NA means continuous infusion (duration is set equal to the interval).
    # Each (strategy, interval) pair gets its own independent dose search.
    strategies <- list(
      list(label = "Extended 3 h",         dur = 3,   intervals = c(8, 12, 24)),
      list(label = "Extended 4 h",         dur = 4,   intervals = c(8, 12, 24)),
      list(label = "Continuous",           dur = NA,  intervals = 24)
    )

    rec_rows <- list()
    # Number of regimens actually searched (impossible ones are skipped below),
    # for the "k of K" counter under the spinner.
    n_rec <- sum(vapply(strategies, function(s)
      sum(is.na(s$dur) | s$dur < s$intervals), numeric(1)))
    k_rec <- 0
    for (strat in strategies) {
      for (tau in strat$intervals) {
        dur_h_rec <- if (is.na(strat$dur)) tau else strat$dur
        if (!is.na(strat$dur) && strat$dur >= tau) next   # e.g. 4 h infusion q6h is fine, but skip impossible
        k_rec <- k_rec + 1
        status("Dose recommendation ", k_rec, " of ", n_rec, ": ",
               strat$label, " q", tau, "h (", length(model_list), " models)…")

        # One dose search per model; the best model's result is reused for the
        # "Best model" column instead of being searched a second time.
        per_m    <- lapply(setNames(names(model_list), names(model_list)),
                           function(nm) dose_search(nm, tau, dur_h_rec))
        best_rec <- per_m[[best_model]]

        # Model-averaged recommendation: weight each model's OWN minimum dose by
        # its performance weight, then round to the nearest 250 mg.
        #
        # A model that cannot reach the target within the daily limit is counted
        # AT THE CAP (max single dose for this interval), not dropped. Dropping it
        # would remove exactly the models that need the most drug and pull the
        # average down. Because its true dose is above the cap, the average is
        # then a lower bound and is shown as ">= dose". Only models whose fit or
        # every simulation failed (max_pct NA) are left out. If every usable
        # model is at the cap, the regimen is reported as not achievable.
        #
        # NOTE the asymmetry - the averaged DOSE comes from all models, but the
        # %fT reported next to it (moa_pct) is re-simulated with the BEST model's
        # parameters only. So that percentage answers "what would the best model
        # predict for this dose", not "what does the ensemble predict". Averaging
        # the per-model percentages instead would be the consistent alternative.
        per_m_doses <- vapply(per_m, function(r) r$dose,    numeric(1))
        per_m_pct   <- vapply(per_m, function(r) r$max_pct, numeric(1))
        usable_m    <- !is.na(w_named) & (!is.na(per_m_doses) | !is.na(per_m_pct))
        capped_m    <- usable_m & is.na(per_m_doses)
        if (any(usable_m) && !all(capped_m[usable_m])) {
          d_used    <- ifelse(capped_m, max_single_dose(tau), per_m_doses)[usable_m]
          w_v       <- w_named[usable_m] / sum(w_named[usable_m])
          moa_dose  <- round(sum(d_used * w_v) / dose_step) * dose_step
          moa_pct   <- sim_tmic_ss(model_list[[best_model]]$ppk_model,
                                    params_per_model[[best_model]],
                                    moa_dose, tau, dur_h_rec,
                                    inits = inits_list[[best_model]])
          moa_rec   <- list(dose = moa_dose, max_pct = round(moa_pct, 1),
                            lower_bound = any(capped_m))
        } else {
          moa_rec <- list(dose = NA_real_, max_pct = NA_real_)
        }
        if (any(capped_m))
          msg("Dose rec [", strat$label, " q", tau, "h] counted at cap (",
              max_single_dose(tau), " mg): ",
              paste(names(model_list)[capped_m], collapse = ", "))

        fmt_rec <- function(rec, tau) {
          if (!is.na(rec$dose)) {
            daily <- rec$dose * (24 / tau)
            pre   <- if (isTRUE(rec$lower_bound)) "≥ " else ""
            if (tau == 24)
              sprintf("%s%g mg/day (%.1f%%)", pre, daily, rec$max_pct)
            else
              sprintf("%s%g mg (%.1f%%)", pre, rec$dose, rec$max_pct)
          } else {
            if (!is.na(rec$max_pct) && rec$max_pct > 0)
              sprintf("Not achievable (max %.1f%%)", rec$max_pct)
            else
              "Not achievable"
          }
        }

        rec_rows[[length(rec_rows) + 1]] <- tibble(
          Infusion        = strat$label,
          Interval        = paste0("q", tau, "h"),
          `Best model`    = fmt_rec(best_rec, tau),
          `Model average` = fmt_rec(moa_rec,  tau),
          best_ok         = as.integer(!is.na(best_rec$dose)),
          moa_ok          = as.integer(!is.na(moa_rec$dose))
        )

        msg("Dose rec [", strat$label, " q", tau, "h] best=",
            if (is.na(best_rec$dose)) "NA" else paste0(best_rec$dose, " mg"),
            " | moa=",
            if (is.na(moa_rec$dose))  "NA" else paste0(moa_rec$dose,  " mg"))
      }
    }
    rec_df <- bind_rows(rec_rows)
    msg("Dose recommendations complete.")

    # ── Render outputs ────────────────────────────────────────────────────────
    status("Rendering results…")
    output$concentrationPlot  <- renderPlotly(combined_plot)
    output$concentrationPlot2 <- renderPlotly(plot_best)
    output$tmic_plot          <- renderPlotly(plot_tmic)

    output$message <- renderUI(HTML(paste0(
      "MAP estimation completed using <strong>posologyr</strong>. ",
      "Best model: <strong>", best_model, "</strong> (highest likelihood weight). ",
      "The %fT>xMIC bar chart shows per-interval target attainment ",
      "(blue = target met, red = target missed)."
    )))

    output$box_tmic_summary <- renderUI({
      if (is.null(last_tmic)) return(NULL)
      colour <- if (last_tmic$pct_tmic >= target_pct) "#2e7d32" else "#c62828"
      fluidRow(
        column(width = 6, offset = 3,
          box(
            title  = tagList(icon("clock"),
                             HTML("<strong style='font-size:18px;'>Last interval %fT>xMIC</strong>")),
            status = "primary", solidHeader = TRUE, width = 12,
            div(style = paste0("text-align:center; padding:20px; color:", colour, ";"),
              h3(paste0(round(last_tmic$pct_tmic, 1), "%")),
              p(paste0("Target: ", target_pct, "% | Threshold: ",
                       round(threshold, 2), " mg/L total (",
                       round(mic_mult * target_mic, 2), " mg/L free)"))
            )
          )
        )
      )
    })

    output$etaPlot <- renderPlot(build_eta_plot(eta_list[[best_model]],
                                                model_list[[best_model]]))
    output$box_eta <- renderUI({
      box(
        title = tagList(icon("chart-area"), " EBE vs prior distribution"),
        status = "primary", solidHeader = TRUE, collapsible = FALSE, width = 12,
        p(sprintf("Individual MAP etas (EBE) of the best model (%s) against the prior distribution it was drawn from.", best_model),
          style = "color: #666; font-size: 13px;"),
        plotOutput("etaPlot", height = "320px")
      )
    })

    output$box_dose_rec <- renderUI({
      box(
        title = tagList(icon("calculator"),
                        HTML("<strong style='font-size:16px;'> Minimum dose to achieve target</strong>")),
        status = "primary", solidHeader = TRUE, width = 12,
        p(paste0("Minimum dose per administration achieving ", target_pct,
                 "% fT>", mic_mult, "×MIC (",
                 round(threshold, 2), " mg/L total) at steady state. ",
                 "Daily dose limit: 6 g/day. ")),
        p(style = "font-size:12px; color:#555;",
          "Model average: weighted mean of each model's own minimum dose. ",
          "Models that cannot reach the target within the limit are counted at ",
          "the maximum dose, so the average is then a lower bound (shown as ≥). ",
          "The % in brackets is the best model's prediction for that dose."),
        DTOutput("dose_rec_table")
      )
    })

    output$dose_rec_table <- renderDT({
      disp <- rec_df %>% select(Infusion, Interval, `Best model`, `Model average`,
                                 best_ok, moa_ok)
      datatable(
        disp,
        options = list(
          dom = "t", pageLength = 20,
          columnDefs = list(
            list(visible = FALSE, targets = c(4, 5))   # hide best_ok, moa_ok
          )
        ),
        rownames = FALSE
      ) %>%
        formatStyle("Best model",    "best_ok",
                    backgroundColor = styleEqual(c(1, 0), c("#d4edda", "#f8d7da"))) %>%
        formatStyle("Model average", "moa_ok",
                    backgroundColor = styleEqual(c(1, 0), c("#d4edda", "#f8d7da")))
    })

    msg("=== core_function COMPLETE ===")
  }

  # ── Save / Load ──────────────────────────────────────────────────────────────
  output$save_state <- downloadHandler(
    filename = function() paste0("mero_state_", Sys.Date(), ".zip"),
    content  = function(file) {
      state <- list(
        weights     = rv$weights,
        creatinines = rv$creatinines,
        albumins    = rv$albumins,
        tdm         = rv$tdm,
        regimens    = rv$regimens,
        target_mic  = input$target_mic,
        mic_mult    = input$mic_multiplier,
        target_pct  = input$target_pct,
        prot_bind   = input$protein_binding
      )
      tmp <- tempfile(fileext = ".rds")
      saveRDS(state, tmp)
      zip(file, tmp, flags = "-j")
      showNotification("State saved.", type = "message")
    }
  )

  observeEvent(input$load_state, {
    req(input$load_state)
    tmp_dir <- file.path(tempdir(), "mero_unzip")
    dir.create(tmp_dir, showWarnings = FALSE)
    unzip(input$load_state$datapath, exdir = tmp_dir)
    rds <- list.files(tmp_dir, "\\.rds$", full.names = TRUE)
    if (length(rds) == 1) {
      s <- readRDS(rds)
      rv$weights     <- s$weights
      rv$creatinines <- s$creatinines
      rv$albumins    <- s$albumins
      rv$tdm         <- s$tdm
      rv$regimens    <- s$regimens
      updateNumericInput(session, "target_mic",     value = s$target_mic)
      updateNumericInput(session, "mic_multiplier", value = s$mic_mult)
      updateNumericInput(session, "target_pct",     value = s$target_pct)
      updateNumericInput(session, "protein_binding",value = s$prot_bind)
      showNotification("State loaded.", type = "message")
    }
    unlink(tmp_dir, recursive = TRUE)
  })
}

shinyApp(ui = ui, server = server)
