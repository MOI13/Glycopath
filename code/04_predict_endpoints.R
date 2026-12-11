# 04_predict_endpoints.R
# Purpose: Predict endpoints: a later first record of each endpoint from
#          diagnoses recorded at or before the first diabetes record.
#
# Inputs (data/clean/): diagnosis_labelled.rds, endpoint_data.rds (from 02)
# Outputs: output/models/screening_results.rds, lasso_coefficients.rds,
#          prediction_results.rds, prediction_fit_stats.rds;
#          output/tables/prediction_hr.docx
#
# Key decisions:
# - Six outcomes as in 03: the two composites (small-vessel, large-vessel), then
#   each endpoint. Each endpoint prediction uses that endpoint's eligible
#   patients from 02 with known sex.
# - Age is the time scale with delayed entry: Surv(dm_age, end_age, event).
#   Attained age is handled by the time scale; age at first diabetes record is
#   not added as a covariate. Sex is in every model.
# - Candidate predictors: every diagnosis recorded at or before the first
#   diabetes visit, except diabetes and the outcome's own codes; the other
#   endpoints are candidates.
# - Step 1: each diagnosis alone, adjusted for sex, with age through the time
#   scale (reported for every diagnosis with at least 50 events among exposed
#   patients).
# - Step 2: LASSO-penalised model (glmnet) on the same candidates (at least 50
#   events among exposed), with sex always kept (unpenalised). The
#   penalty is chosen by 5-fold cross-validation (lambda.1se, the simpler
#   model within one SE of the best). Selected diagnoses are refit in an
#   ordinary multi-comorbidity model to report HRs and 95% CIs.
# - Discrimination: Harrell's C of the refit step 2 model (apparent, no
#   external validation).


# 0. Setup ===============================================================
rm(list = ls())
gc()

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, survival, glmnet, broom, flextable, officer)

DATA_FOLDER <- "data/clean/"
MODEL_FOLDER <- "output/models/"
TABLE_FOLDER <- "output/tables/"
dir.create(MODEL_FOLDER, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_FOLDER, recursive = TRUE, showWarnings = FALSE)

DIABETES_CODE <- "0401"
MIN_EVENTS <- 50   # events among exposed patients
N_FOLDS <- 5       # cross-validation folds for the LASSO penalty
set.seed(2026)

OUTCOMES <- list(
  small_vessel = c("0703", "1401"),  # retinopathy, CKD
  large_vessel = c("0910", "1999"),  # ischemic heart disease, amputation
  retinopathy = "0703", ckd = "1401", ihd = "0910", amputation = "1999"
)

OUTCOME_NAMES <- c(
  small_vessel = "Small-vessel", large_vessel = "Large-vessel",
  retinopathy = "Retinopathy", ckd = "CKD", ihd = "Ischemic heart disease", amputation = "Amputation"
)


# 1. Load ================================================================
diagnosis_data <- readRDS(file.path(DATA_FOLDER, "diagnosis_labelled.rds"))
endpoint_data <- readRDS(file.path(DATA_FOLDER, "endpoint_data.rds"))


# 2. Diagnoses at or before the First Diabetes Visit ====================
dm_visits <- unique(endpoint_data[, .(patient_id, dm_visit)])

baseline_dx <- diagnosis_data[code4 != DIABETES_CODE]
baseline_dx[dm_visits, on = "patient_id", dm_visit := i.dm_visit]
baseline_dx <- baseline_dx[!is.na(dm_visit) & visit_index <= dm_visit]
baseline_dx[, dx_column := paste0("dx_", code4)]

# One count column per diagnosis (converted to 0/1 per model), most frequent first
dx_order <- baseline_dx[, .N, by = dx_column][order(-N), dx_column]
dx_wide <- dcast(baseline_dx, patient_id ~ dx_column, fun.aggregate = length, value.var = "code4")

# Labels for the results table
term_labels <- rbind(
  data.table(term = "male", label = "Male (vs female)"),
  unique(baseline_dx[, .(term = dx_column, label = label_en)])
)
term_labels[, order := match(term, c("male", dx_order))]


# 3. Predict Each Endpoint ===============================================

## Analysis data for one outcome ------------------------------------------
prepare_data <- function(outcome_name) {
  dat <- endpoint_data[
    outcome == outcome_name & eligible == TRUE & !is.na(sex),
    .(patient_id, dm_age, end_age, event, male = as.integer(sex == "Male"))
  ]
  dat <- merge(dat, dx_wide, by = "patient_id", all.x = TRUE)
  
  # Baseline diagnoses as 0/1, minus this outcome's own codes
  dx_cols <- setdiff(intersect(dx_order, names(dat)), paste0("dx_", OUTCOMES[[outcome_name]]))
  dat[, (dx_cols) := lapply(.SD, function(x) as.integer(!is.na(x) & x > 0)), .SDcols = dx_cols]
  list(dat = dat, dx_cols = dx_cols)
}

## Step 1: each diagnosis alone, adjusted for age and sex -----------------
screen_diagnoses <- function(dat, dx_cols) {
  rbindlist(lapply(dx_cols, function(cl) {
    n_events <- sum(dat$event[dat[[cl]] == 1L])
    if (n_events < MIN_EVENTS) {
      return(data.table(term = cl, estimate = NA_real_, conf.low = NA_real_, conf.high = NA_real_, events_exposed = n_events))
    }
    fit <- coxph(as.formula(paste("Surv(dm_age, end_age, event) ~ male +", cl)), data = dat)
    as.data.table(tidy(fit, exponentiate = TRUE, conf.int = TRUE))[
      term == cl, .(term, estimate, conf.low, conf.high, events_exposed = n_events)
    ]
  }), use.names = TRUE)
}

## Step 2: LASSO selection, then refit of the selected diagnoses ---------
fit_model <- function(dat, terms) {
  coxph(as.formula(paste("Surv(dm_age, end_age, event) ~", paste(terms, collapse = " + "))), data = dat)
}

lasso_select <- function(dat, candidates) {
  x <- as.matrix(dat[, c("male", candidates), with = FALSE])
  y <- Surv(dat$dm_age, dat$end_age, dat$event)
  
  # Sex is never penalised, so it always stays in the model
  cv <- cv.glmnet(x, y, family = "cox", nfolds = N_FOLDS,
                  penalty.factor = c(0, rep(1, length(candidates))))
  
  b <- as.matrix(coef(cv, s = "lambda.1se"))
  data.table(term = rownames(b), lasso_coef = b[, 1], lambda = cv$lambda.1se)
}

## Run both steps for every outcome --------------------------------------
screening_results <- list()
lasso_coefficients <- list()
prediction_results <- list()
prediction_fit_stats <- list()

for (o in names(OUTCOMES)) {
  message("Predicting endpoint: ", o)
  prep <- prepare_data(o)
  
  # Step 1: each diagnosis alone, adjusted for sex (age through the time scale)
  screen <- screen_diagnoses(prep$dat, prep$dx_cols)
  
  # Step 2a: LASSO on candidates with at least 50 events among exposed
  candidates <- screen[!is.na(estimate), term]
  lasso <- lasso_select(prep$dat, candidates)[, outcome := o]
  lasso_coefficients[[o]] <- lasso
  screen[, selected := term %chin% lasso[term %chin% candidates & lasso_coef != 0, term]]
  
  # Sex-only model supplies the step 1 row for male
  base <- as.data.table(tidy(fit_model(prep$dat, "male"), exponentiate = TRUE, conf.int = TRUE))
  screening_results[[o]] <- rbind(
    base[, .(term, estimate, conf.low, conf.high, events_exposed = NA_real_, selected = TRUE)],
    screen
  )[, outcome := o]
  
  # Step 2b: refit the LASSO-selected diagnoses for HRs and 95% CIs
  fit <- fit_model(prep$dat, c("male", screen[selected == TRUE, term]))
  prediction_results[[o]] <- as.data.table(tidy(fit, exponentiate = TRUE, conf.int = TRUE))[, outcome := o]
  prediction_fit_stats[[o]] <- data.table(
    outcome = o, patients = fit$n, events = fit$nevent,
    candidates = length(candidates), selected = sum(screen$selected),
    c_index = summary(fit)$concordance[["C"]], c_index_se = summary(fit)$concordance[["se(C)"]]
  )
}

screening_results <- rbindlist(screening_results)
lasso_coefficients <- rbindlist(lasso_coefficients)
prediction_results <- rbindlist(prediction_results)
prediction_fit_stats <- rbindlist(prediction_fit_stats)

prediction_fit_stats
screening_results[, .(selected = sum(selected, na.rm = TRUE)), by = outcome]


# 4. Results Tables ======================================================
# One table per outcome: rows = predictors; columns = events among exposed,
# age- and sex-adjusted HR (step 1), multi-comorbidity HR (step 2 refit,
# blank if not selected by the LASSO).
format_hr <- function(est, lo, hi) fifelse(is.na(est), "", sprintf("%.2f (%.2f, %.2f)", est, lo, hi))

results_table <- function(o) {
  tab <- screening_results[outcome == o, .(term, events_exposed, step1 = format_hr(estimate, conf.low, conf.high))]
  tab[prediction_results[outcome == o], on = "term", step2 := format_hr(i.estimate, i.conf.low, i.conf.high)]
  tab[is.na(step2), step2 := ""]
  tab <- merge(tab, term_labels, by = "term")[order(order)]
  tab[, .(
    Predictor = label,
    `Events among exposed` = fifelse(is.na(events_exposed), "", formatC(events_exposed, format = "d", big.mark = ",")),
    `Age- and sex-adjusted HR (95% CI)` = step1,
    `Multi-comorbidity HR (95% CI)` = step2
  )]
}

format_table <- function(tab) {
  flextable(tab) |>
    fontsize(size = 8, part = "all") |>
    padding(padding.top = 1, padding.bottom = 1, part = "all") |>
    width(j = 1, width = 2.6) |>
    width(j = 2, width = 0.9) |>
    width(j = 3:4, width = 1.5) |>
    set_table_properties(layout = "fixed")
}

fit_table <- prediction_fit_stats[, .(
  Outcome = OUTCOME_NAMES[outcome], Patients = format(patients, big.mark = ","),
  Events = format(events, big.mark = ","), `Candidates / selected` = paste(candidates, "/", selected),
  `C-index (SE)` = sprintf("%.3f (%.3f)", c_index, c_index_se)
)]


# 5. Save ================================================================
saveRDS(screening_results, file.path(MODEL_FOLDER, "screening_results.rds"))
saveRDS(lasso_coefficients, file.path(MODEL_FOLDER, "lasso_coefficients.rds"))
saveRDS(prediction_results, file.path(MODEL_FOLDER, "prediction_results.rds"))
saveRDS(prediction_fit_stats, file.path(MODEL_FOLDER, "prediction_fit_stats.rds"))

# US Letter portrait (6.5 in of text width); one table per page.
doc <- read_docx() |>
  body_set_default_section(prop_section(
    page_size = page_size(width = 8.5, height = 11, orient = "portrait"),
    page_margins = page_mar(top = 1, bottom = 1, left = 1, right = 1)
  )) |>
  body_add_par("Model summary", style = "heading 2") |>
  body_add_flextable(flextable(fit_table) |> fontsize(size = 9, part = "all") |> autofit())

for (o in names(OUTCOMES)) {
  doc <- doc |>
    body_add_break() |>
    body_add_par(OUTCOME_NAMES[[o]], style = "heading 2") |>
    body_add_flextable(format_table(results_table(o)))
}

print(doc, target = file.path(TABLE_FOLDER, "prediction_hr_v2.docx"))