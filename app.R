# =====================================================================
# Triage decision-support dashboard (Shiny)
# Proyecto Integrador Salud - CDSS v2 (rules + FCA implications + contraindications)
# Needs in the same folder: app_data.rds (created by the qmd)
# =====================================================================
suppressPackageStartupMessages({
  library(shiny)
  library(Matrix)
  library(dplyr)
  library(purrr)
  library(stringr)
  library(tibble)
  library(DT)
  library(visNetwork)
})

D <- readRDS("app_data.rds")

lab_cols <- c("WBC_10e3_uL", "Troponin_I_ng_L", "Lactate_mmol_L",
              "Creatinine_mg_dL", "Glucose_mg_dL")
dx_names <- colnames(D$train_dx)
msg_dt <- function(text) datatable(tibble(Message = text), rownames = FALSE,
                                   options = list(dom = "t", ordering = FALSE))
pretty   <- function(x) str_replace_all(str_remove(x, "^(DX_|REC_|SYM_|LAB_|RF_)"), "_", " ")

# ---------------------------------------------------------------------
# 1. Discretization (same function and cut-offs as in the report)
# ---------------------------------------------------------------------
discretize_clinical <- function(df) {
  df |>
    mutate(
      Troponin_category    = case_when(is.na(Troponin_I_ng_L) ~ "Troponin_NotMeasured",
                                       Troponin_I_ng_L >= 50 ~ "Troponin_High",
                                       TRUE ~ "Troponin_Normal"),
      SpO2_category        = case_when(is.na(SpO2_pct) ~ "SpO2_NotMeasured",
                                       SpO2_pct < 92 ~ "SpO2_Low",
                                       TRUE ~ "SpO2_Normal"),
      WBC_category         = case_when(is.na(WBC_10e3_uL) ~ "WBC_NotMeasured",
                                       WBC_10e3_uL > 12 ~ "WBC_High",
                                       TRUE ~ "WBC_Normal"),
      Creatinine_category  = case_when(is.na(Creatinine_mg_dL) ~ "Creatinine_NotMeasured",
                                       Creatinine_mg_dL >= 2.0 ~ "Creatinine_High",
                                       TRUE ~ "Creatinine_Normal"),
      Lactate_category     = case_when(is.na(Lactate_mmol_L) ~ "Lactate_NotMeasured",
                                       Lactate_mmol_L >= 2.0 ~ "Lactate_High",
                                       TRUE ~ "Lactate_Normal"),
      Systolic_category    = case_when(is.na(Systolic_BP_mmHg) ~ "Systolic_NotMeasured",
                                       Systolic_BP_mmHg < 90 ~ "Systolic_Low",
                                       TRUE ~ "Systolic_Normal"),
      Glucose_category     = case_when(is.na(Glucose_mg_dL) ~ "Glucose_NotMeasured",
                                       Glucose_mg_dL > 250 ~ "Glucose_High",
                                       TRUE ~ "Glucose_Normal"),
      Age_category         = case_when(is.na(Age_Years) ~ "Age_NotMeasured",
                                       Age_Years >= 65 ~ "Age_High",
                                       TRUE ~ "Age_Normal"),
      Heart_rate_category  = case_when(is.na(Heart_Rate_bpm) ~ "Heart_rate_NotMeasured",
                                       Heart_Rate_bpm > 90 ~ "Heart_rate_High",
                                       TRUE ~ "Heart_rate_Normal"),
      Temperature_category = case_when(is.na(Temp_C) ~ "Temperature_NotMeasured",
                                       Temp_C >= 38.0 ~ "Temperature_High",
                                       TRUE ~ "Temperature_Normal"),
      Sex_category         = paste0("Sex_", Biological_Sex)
    )
}

# one-row data frame of raw values -> 0/1 vector over the observable items
patient_vector <- function(df) {
  d <- discretize_clinical(df)
  p <- setNames(numeric(length(D$obs_items)), D$obs_items)
  bins <- intersect(D$bin_items, names(d))
  p[bins] <- as.numeric(unlist(d[1, bins]))
  cat_cols <- grep("_category$", names(d), value = TRUE)
  cats <- vapply(cat_cols, \(cn) as.character(d[[cn]][1]), character(1))
  cats <- unname(cats[cats %in% D$obs_items])
  p[cats] <- 1
  p[is.na(p)] <- 0
  p
}

# ---------------------------------------------------------------------
# 2. Recommendation engine v2 (same logic as Section 3.4 of the report)
# ---------------------------------------------------------------------
compatible <- function(S) any(map_lgl(D$allowed_sets, \(a) all(S %in% a)))
implied    <- function(d) setdiff(colnames(D$implies)[D$implies[d, ] == 1], d)
standard_rec <- function(d, min_conf = 0.5) names(which(D$p_rec_dx[d, ] >= min_conf))

select_dx <- function(p, sat) {
  pat_findings <- D$score_items[p[D$score_items] == 1]
  if (length(sat) == 0)
    return(list(selected = character(), closed = character(),
                unexplained = pat_findings, cands = character(),
                explained = list(), findings = pat_findings))

  dx   <- D$rule_dx[sat]
  cols <- intersect(colnames(D$Ld), D$score_items)
  Lf   <- D$Ld[sat, cols, drop = FALSE]
  expl <- lapply(split(seq_along(sat), dx),
                 \(r) cols[Matrix::colSums(Lf[r, , drop = FALSE]) > 0])
  cf <- tapply(D$rule_conf[sat], dx, max)
  lf <- tapply(D$rule_lift[sat], dx, max)

  remaining <- pat_findings
  selected  <- character()
  repeat {
    left <- setdiff(names(expl), selected)
    if (length(left) == 0 || length(remaining) == 0) break
    gains <- vapply(left, \(d) length(intersect(expl[[d]], remaining)), integer(1))
    ord   <- left[order(-gains, -cf[left], -lf[left])]   # ties: most specific (highest lift)
    pick  <- NULL
    for (d in ord) {
      if (gains[[d]] == 0) break
      if (compatible(c(selected, d))) { pick <- d; break }
    }
    if (is.null(pick)) break
    selected  <- c(selected, pick)
    remaining <- setdiff(remaining, expl[[pick]])
  }
  closed <- unique(c(selected, unlist(map(selected, implied))))
  list(selected = selected, closed = closed, unexplained = remaining,
       cands = names(expl), explained = expl, findings = pat_findings)
}

recommend <- function(p, n_miss) {
  # rules that fire: all items of the antecedent present in the patient
  fired <- as.vector(D$Ld %*% p[colnames(D$Ld)])
  sat   <- which(fired == D$rule_n)
  sd    <- select_dx(p, sat)
  sel   <- sd$closed

  # diagnoses: where does each one come from?
  dx_tab <- tibble(
    Diagnosis = sel,
    Source = ifelse(sel %in% sd$selected,
                    "Probabilistic: association rules (best explanation of the findings)",
                    map_chr(sel, \(d) {
                      by <- intersect(sd$selected, names(which(D$implies[, d] == 1)))
                      paste0("Exact: implication in the formal context (",
                             paste(pretty(by), collapse = ", "), " -> ", pretty(d), ")")
                    })),
    Explains = map_chr(sel, \(d) if (d %in% sd$selected)
      paste(pretty(sd$explained[[d]]), collapse = ", ") else "(follows from the diagnosis above)")
  )

  # treatments of the selected diagnoses (training frequency >= 0.5)
  plan_tab <- map(sel, \(d) {
    t <- standard_rec(d)
    tibble(Treatment = t, Probability = as.numeric(D$p_rec_dx[d, t]), Diagnosis = d)
  }) |> list_rbind()
  if (nrow(plan_tab) == 0)
    plan_tab <- tibble(Treatment = character(), Probability = numeric(), Diagnosis = character())
  if (nrow(plan_tab) > 0) {
    plan_tab <- plan_tab |>
      group_by(Treatment) |>
      summarise(Probability = max(Probability),
                Diagnosis = paste(pretty(Diagnosis), collapse = ", "), .groups = "drop") |>
      mutate(Source = ifelse(Probability >= 1 - 1e-9,
                             "Exact: implication in the formal context (diagnosis -> treatment, P = 1)",
                             "Probabilistic: P(treatment | diagnosis) in the training data"))
  } else {
    plan_tab <- tibble(Treatment = character(), Probability = numeric(),
                       Diagnosis = character(), Source = character())
  }

  # contraindication layer (stratified negative rules, Section 4)
  cands  <- union(sel, sd$cands)
  hits   <- D$contra |> filter(dx %in% cands, p[A] == 1)
  no_alerts <- tibble(Prohibition = character(), Because = character(),
                      Diagnosis = character(), Replaces = character())
  alerts <- no_alerts
  if (nrow(hits) > 0) {
    planned <- plan_tab$Treatment
    alerts <- hits |>
      group_by(prohibition) |>
      summarise(
        Because   = paste(pretty(unique(A)), collapse = "; "),
        Diagnosis = paste(pretty(unique(dx)),
                          ifelse(unique(dx) %in% sel, "", " (candidate, not selected)"),
                          collapse = ", ", sep = ""),
        Replaces  = {
          r <- intersect(unique(treatment), planned)
          if (length(r)) paste(pretty(r), collapse = "; ")
          else "no planned treatment (the prohibition is added as a precaution)"
        }, .groups = "drop") |>
      rename(Prohibition = prohibition)
    plan_tab <- plan_tab |> filter(!Treatment %in% hits$treatment)
    plan_tab <- bind_rows(plan_tab,
      tibble(Treatment = unique(hits$prohibition), Probability = 1,
             Diagnosis = alerts$Diagnosis[match(unique(hits$prohibition), alerts$Prohibition)],
             Source = "Contraindication rule (confidence 1, Fisher p < 1e-10)"))
  }

  status <- dplyr::case_when(
    length(sel) == 0                ~ "Insufficient evidence",
    length(sd$unexplained) >= 2     ~ "Inconsistent record",
    n_miss >= 3                     ~ "Low reliability: labs missing",
    TRUE                            ~ "OK"
  )
  if (status %in% c("Insufficient evidence", "Inconsistent record")) {
    plan_tab <- plan_tab[0, ]
    alerts <- no_alerts
  }

  list(p = p, sat = sat, sd = sd, dx_tab = dx_tab, plan_tab = plan_tab,
       alerts = alerts, status = status, n_miss = n_miss)
}

# convenience for testing outside the app
recommend_df <- function(df) {
  recommend(patient_vector(df), sum(is.na(df[, lab_cols])))
}

# ---------------------------------------------------------------------
# 3. Interface
# ---------------------------------------------------------------------
rf_items  <- D$bin_items[str_detect(D$bin_items, "^RF_")]
sym_items <- D$bin_items[str_detect(D$bin_items, "^SYM_")]
lab_items <- D$bin_items[str_detect(D$bin_items, "^LAB_")]
choices   <- function(x) setNames(x, pretty(x))

num_na <- function(id, label, value, step = NA) {
  tagList(
    conditionalPanel(sprintf("!input.na_%s", id),
                     numericInput(id, label, value, step = step)),
    checkboxInput(paste0("na_", id), paste(label, "- not measured"), FALSE)
  )
}

ui <- fluidPage(
  titlePanel("Triage decision-support dashboard"),
  sidebarLayout(
    sidebarPanel(
      width = 4,
      selectInput("case", "Patient",
                  c("Manual profile (normal values)" = "manual",
                    setNames(D$new_raw$Case_ID, D$new_raw$Case_ID))),
      helpText("Select one of the 15 triage cases, or start from any case and edit the values."),
      h4("Measurements"),
      selectInput("sex", "Biological sex", D$sex_levels),
      numericInput("age", "Age (years)", 50),
      numericInput("sbp", "Systolic BP (mmHg)", 120),
      numericInput("hr", "Heart rate (bpm)", 80),
      numericInput("spo2", "SpO2 (%)", 97),
      numericInput("temp", "Temperature (C)", 36.8, step = 0.1),
      num_na("wbc",  "WBC (10e3/uL)", 8, 0.1),
      num_na("trop", "Troponin I (ng/L)", 5),
      num_na("lact", "Lactate (mmol/L)", 1, 0.1),
      num_na("creat", "Creatinine (mg/dL)", 1, 0.1),
      num_na("gluc", "Glucose (mg/dL)", 100),
      h4("History, symptoms and tests"),
      checkboxGroupInput("rf",  "Risk factors / history", choices(rf_items)),
      checkboxGroupInput("sym", "Symptoms and signs", choices(sym_items)),
      checkboxGroupInput("lab", "Laboratory / imaging findings", choices(lab_items))
    ),
    mainPanel(
      width = 8,
      tabsetPanel(
        tabPanel("Recommendation",
          br(), uiOutput("status_ui"), uiOutput("alerts_ui"),
          helpText(strong("How to read the Source column. "),
                   "Exact: always true in the 7500 historical episodes (implication of the formal context).",
                   " Probabilistic: derived from association rules or from conditional frequencies.",
                   " Contraindication: negative rule found in the stratified analysis (confidence 1).",
                   " The data are simulated and the output is not clinical advice."),
          h4("Diagnoses"), DTOutput("dx_tbl"), uiOutput("unexpl_ui"),
          h4("Recommended actions"), DTOutput("plan_tbl"),
          h4("Clinical items considered by the engine"),
          p("Risk factors, symptoms, laboratory signs and abnormal measurements of the current patient."),
          textOutput("items_txt")),
        tabPanel("Activated rules",
          br(), p("Association rules whose antecedent is fully present in the patient and whose
                   consequent is one of the selected or candidate diagnoses."),
          DTOutput("rules_tbl")),
        tabPanel("Similar patients and phenotype",
          br(), uiOutput("pheno_ui"),
          h4("Most similar historical patients (Jaccard similarity on the clinical items)"),
          DTOutput("sim_tbl")),
        tabPanel("Knowledge graph",
          br(),
          fluidRow(
            column(4, selectInput("g_dx", "Syndrome (diagnosis)", setNames(dx_names, pretty(dx_names)))),
            column(4, selectInput("g_unit", "Hospital unit", c("All", sort(unique(D$unit_train))))),
            column(2, sliderInput("g_conf", "Min. confidence", 0.5, 1, 0.6, step = 0.05)),
            column(2, sliderInput("g_n", "Min. patients", 5, 100, 10, step = 5))
          ),
          p("Each arrow goes from a finding A to the diagnosis: its width is the confidence P(diagnosis | A)
             among the training patients of the selected unit. Orange nodes are present in the current patient."),
          visNetworkOutput("graph", height = "520px")),
        tabPanel("About",
          br(),
          p("Recommender v2 of the report: association rules mined from 7500 historical episodes
             (supp >= 0.5%, conf >= 0.8) with an evidence filter, selection of the diagnoses that best
             explain the findings (compatible with observed comorbidities), exact diagnosis implications
             from the formal context, treatments with P(treatment | diagnosis) >= 0.5, and a contraindication
             layer from the stratified negative-rule analysis. The data are simulated and the output is
             not clinical advice."))
      )
    )
  )
)

# ---------------------------------------------------------------------
# 4. Server
# ---------------------------------------------------------------------
server <- function(input, output, session) {

  # load a case into the inputs
  observeEvent(input$case, {
    if (input$case == "manual") {
      vals <- list(age = 50, sbp = 120, hr = 80, spo2 = 97, temp = 36.8,
                   wbc = 8, trop = 5, lact = 1, creat = 1, gluc = 100)
      iwalk(vals, \(v, id) updateNumericInput(session, id, value = v))
      for (id in c("wbc", "trop", "lact", "creat", "gluc"))
        updateCheckboxInput(session, paste0("na_", id), value = FALSE)
      updateCheckboxGroupInput(session, "rf",  selected = character())
      updateCheckboxGroupInput(session, "sym", selected = character())
      updateCheckboxGroupInput(session, "lab", selected = character())
      return()
    }
    r <- D$new_raw[D$new_raw$Case_ID == input$case, ]
    updateSelectInput(session, "sex", selected = r$Biological_Sex)
    num <- c(age = "Age_Years", sbp = "Systolic_BP_mmHg", hr = "Heart_Rate_bpm",
             spo2 = "SpO2_pct", temp = "Temp_C")
    iwalk(num, \(col, id) updateNumericInput(session, id, value = r[[col]]))
    labs <- c(wbc = "WBC_10e3_uL", trop = "Troponin_I_ng_L", lact = "Lactate_mmol_L",
              creat = "Creatinine_mg_dL", gluc = "Glucose_mg_dL")
    iwalk(labs, \(col, id) {
      updateCheckboxInput(session, paste0("na_", id), value = is.na(r[[col]]))
      if (!is.na(r[[col]])) updateNumericInput(session, id, value = r[[col]])
    })
    on <- \(items) items[map_lgl(items, \(i) isTRUE(r[[i]] == 1))]
    updateCheckboxGroupInput(session, "rf",  selected = on(rf_items))
    updateCheckboxGroupInput(session, "sym", selected = on(sym_items))
    updateCheckboxGroupInput(session, "lab", selected = on(lab_items))
  })

  # raw profile -> items -> recommendation
  raw_df <- reactive({
    na_or <- \(id, v) if (isTRUE(input[[paste0("na_", id)]])) NA_real_ else as.numeric(v)
    row <- tibble(
      Case_ID = "CURRENT", Biological_Sex = input$sex,
      Age_Years = as.numeric(input$age), Systolic_BP_mmHg = as.numeric(input$sbp),
      Heart_Rate_bpm = as.numeric(input$hr), SpO2_pct = as.numeric(input$spo2),
      Temp_C = as.numeric(input$temp),
      WBC_10e3_uL = na_or("wbc", input$wbc), Troponin_I_ng_L = na_or("trop", input$trop),
      Lactate_mmol_L = na_or("lact", input$lact), Creatinine_mg_dL = na_or("creat", input$creat),
      Glucose_mg_dL = na_or("gluc", input$gluc)
    )
    sel  <- c(input$rf, input$sym, input$lab)
    bins <- as_tibble(setNames(as.list(as.numeric(D$bin_items %in% sel)), D$bin_items))
    bind_cols(row, bins)
  })

  rec <- reactive({
    df <- raw_df()
    recommend(patient_vector(df), sum(is.na(df[, lab_cols])))
  })

  output$status_ui <- renderUI({
    r <- rec(); s <- r$status
    col <- if (s == "OK") "#d4edda" else if (str_detect(s, "^Low")) "#fff3cd" else "#f8d7da"
    msg <- switch(s,
      "OK" = "A plan is issued.",
      "Low reliability: labs missing" = paste0(
        "A plan is issued, but ", r$n_miss, " of the 5 laboratory values are not measured; ",
        "interpret it with caution."),
      "Insufficient evidence" = paste(
        "No diagnosis is supported by a specific finding (symptom or laboratory sign).",
        "No automatic plan is issued; clinical review is needed."),
      "Inconsistent record" = paste(
        "Two or more findings cannot be explained by any diagnosis compatible with the combinations",
        "observed in the historical data: the record may be corrupted, or the findings may come from",
        "unrelated diseases. No automatic plan is issued; clinical review is needed."),
      "")
    div(style = paste0("padding:10px;border-radius:6px;background:", col, ";margin-bottom:10px;"),
        strong("Case status: "), s, tags$br(), msg)
  })

  output$alerts_ui <- renderUI({
    a <- rec()$alerts
    if (nrow(a) == 0) return(NULL)
    div(style = "padding:10px;border-radius:6px;background:#f8d7da;border:1px solid #dc3545;margin-bottom:10px;",
        strong("Contraindication alert"),
        tags$ul(pmap(a, \(Prohibition, Because, Diagnosis, Replaces)
          tags$li(strong(pretty(Prohibition)), tags$br(),
                  "Because of: ", Because, tags$br(),
                  "Diagnosis concerned: ", Diagnosis, tags$br(),
                  "Replaces: ", Replaces))))
  })

  output$unexpl_ui <- renderUI({
    r <- rec(); u <- r$sd$unexplained
    if (length(u) == 0) return(NULL)
    extra <- if (r$status == "Inconsistent record")
      " The diagnoses above explain only part of the findings, so they must not be used as a diagnosis."
    else ""
    div(style = "padding:8px;border-radius:6px;background:#fff3cd;margin:8px 0;",
        strong("Findings not explained by the diagnoses above: "),
        paste0(paste(pretty(u), collapse = ", "), ".", extra))
  })

  output$dx_tbl <- renderDT({
    t <- rec()$dx_tab
    if (nrow(t) == 0) return(msg_dt("No diagnosis is supported by a specific finding."))
    datatable(transmute(t, Diagnosis = pretty(Diagnosis), Source,
                        `Findings explained` = Explains),
              rownames = FALSE, options = list(dom = "t", pageLength = 10))
  })

  output$plan_tbl <- renderDT({
    t <- rec()$plan_tab
    if (nrow(t) == 0) return(msg_dt("No automatic plan."))
    datatable(transmute(t, Treatment = pretty(Treatment), Probability = round(Probability, 2),
                        `For diagnosis` = Diagnosis, Source),
              rownames = FALSE, options = list(dom = "t", pageLength = 10))
  })

  output$items_txt <- renderText({
    p <- rec()$p
    paste(names(p)[p == 1 & names(p) %in% union(D$score_items, D$sim_items)], collapse = ", ")
  })

  output$rules_tbl <- renderDT({
    r <- rec()
    dx_show <- union(r$sd$closed, r$sd$cands)
    idx <- r$sat[D$rule_dx[r$sat] %in% dx_show]
    if (length(idx) == 0) return(msg_dt("No rule fires for this patient."))
    t <- tibble(Antecedent = D$lhs_lab[idx], Diagnosis = pretty(D$rule_dx[idx]),
                Confidence = round(D$rule_conf[idx], 3), Lift = round(D$rule_lift[idx], 2),
                Support = round(D$rule_supp[idx], 4),
                Selected = D$rule_dx[idx] %in% r$sd$selected) |>
      arrange(desc(Selected), desc(Confidence), desc(Lift))
    datatable(t, rownames = FALSE, filter = "top", options = list(pageLength = 10))
  })

  output$pheno_ui <- renderUI({
    r   <- rec()
    sel <- r$sd$closed
    if (length(sel) == 0) return(p("No phenotype: no diagnosis selected."))
    same <- which(rowSums(D$train_dx[, sel, drop = FALSE]) == length(sel) &
                    D$train_dx_n == length(sel))
    if (length(same) == 0)
      return(p("The selected combination of diagnoses does not occur in the historical data."))
    prev  <- Matrix::colMeans(D$Xobs[same, , drop = FALSE])
    intent <- names(prev)[prev == 1]
    intent <- intent[!str_detect(intent, "_(Normal|NotMeasured)$|^Sex_")]
    units <- sort(table(D$unit_train[same]), decreasing = TRUE)
    tagList(
      h4("Phenotype (formal concept) of the patient"),
      p(strong("Diagnoses: "), paste(pretty(sel), collapse = " + "), " - ",
        length(same), " historical patients with exactly this combination."),
      p(strong("Hospital units: "),
        paste0(names(units), " (", as.integer(units), ")", collapse = "; ")),
      p(strong("Items shared by 100% of these patients (intent): "),
        if (length(intent)) paste(intent, collapse = ", ") else "none")
    )
  })

  output$sim_tbl <- renderDT({
    p <- rec()$p
    a <- p[D$sim_items]
    inter <- as.vector(D$Xsim %*% a)
    sim   <- inter / (D$train_n + sum(a) - inter)
    sim[is.nan(sim)] <- 0
    top <- order(-sim)[1:10]
    dxs <- apply(D$train_dx[top, , drop = FALSE] == 1, 1, \(r) paste(pretty(dx_names[r]), collapse = " + "))
    rcs <- apply(D$train_rec[top, , drop = FALSE] == 1, 1,
                 \(r) paste(pretty(colnames(D$train_rec)[r]), collapse = "; "))
    datatable(tibble(Patient = rownames(D$train_dx)[top], Similarity = round(sim[top], 3),
                     Unit = D$unit_train[top], Triage = D$triage_train[top],
                     Diagnoses = dxs, Treatments = rcs),
              rownames = FALSE, options = list(dom = "t"))
  })

  output$graph <- renderVisNetwork({
    sub <- if (input$g_unit == "All") seq_along(D$unit_train) else which(D$unit_train == input$g_unit)
    y   <- as.numeric(D$train_dx[sub, input$g_dx])
    validate(need(sum(y) > 0, "No patient with this diagnosis in the selected unit."))
    Xs  <- D$Xobs[sub, D$graph_items, drop = FALSE]
    n_A  <- Matrix::colSums(Xs)
    n_Ad <- as.vector(Matrix::crossprod(Xs, y))
    e <- tibble(A = D$graph_items, n_A = as.numeric(n_A), n = n_Ad) |>
      filter(n_A > 0) |>
      mutate(conf = n / n_A, lift = conf / (sum(y) / length(sub))) |>
      filter(n >= input$g_n, conf >= input$g_conf) |>
      arrange(desc(lift), desc(n)) |> head(25)
    validate(need(nrow(e) > 0, "No finding satisfies the thresholds: lower them."))
    cur <- rec()$p
    nodes <- bind_rows(
      tibble(id = e$A, label = pretty(e$A), shape = "box",
             color = ifelse(cur[e$A] == 1, "#fd7e14", "#a8c5e8")),
      tibble(id = input$g_dx, label = pretty(input$g_dx), shape = "ellipse", color = "#d9534f")
    )
    edges <- tibble(from = e$A, to = input$g_dx, arrows = "to",
                    width = 1 + 4 * (e$conf - input$g_conf) / max(1 - input$g_conf, 0.01),
                    title = paste0("conf = ", round(e$conf, 3), ", n = ", e$n))
    visNetwork(nodes, edges) |> visLayout(randomSeed = 1) |>
      visOptions(highlightNearest = TRUE)
  })
}

shinyApp(ui, server)
