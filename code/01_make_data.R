# 01_make_data.R
# Purpose: Import and preprocess the raw CAMDA Gen 3 diabetes dataset.
#          Build a patient-level sex table and a visit-level table with ages
#          and diagnoses, linked by patient_id.
#
# Outputs (data/clean/):
# - patient_data.rds  : one row per patient (sex).
# - visit_dx_wide.rds : one row per original visit (all visits kept), with
#                       age_observed, age_imputed, age_was_imputed, and
#                       diagnosis_1 ... diagnosis_15. Diagnosis columns hold
#                       only codes first recorded at that visit; visits with
#                       no new diagnosis are all NA.
#
# Key decisions:
# - Use the raw file; the pre-processed file drops amputation (1999).
# - Sex: 1111 = male, 2222 = female, coded in the first visit. If several sex
#   codes occur, keep the most frequent; ties stay NA.
# - Age: codes 9000-9120 = age 0-120 (age = code - 9000). If a visit has
#   several age codes, keep the older age.
# - Diagnoses: keep only the first appearance of each code (chronic conditions).
# - Missing age: average of the nearest previous and next visit ages (age-only
#   visits included), rounded half to even; the first visit takes the next age
#   and the last visit the previous age. Ages are imputed for every visit, and
#   observed and imputed ages are kept in separate columns. This matches the
#   pre-processed file for 96.8% of imputed and 99.999% of observed ages.
# - All visits are kept (including empty and age-only visits); no patients are dropped.
# - Decreasing ages are checked.


# 0. Setup =============================================================
rm(list = ls())
gc()

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, jsonlite)

RAW_FOLDER <- "data/raw/"
OUTPUT_FOLDER <- "data/clean/"
INPUT_FILE <- file.path(RAW_FOLDER, "daae_generated_diabetes_patients_camda_gen3.json")
dir.create(OUTPUT_FOLDER, recursive = TRUE, showWarnings = FALSE)

# Add the non-key columns of y to x by reference (left join), keeping the row order of x.
add_cols <- function(x, y, on, fill0 = NULL) {
  cols <- setdiff(names(y), on)
  x[y, on = on, (cols) := mget(paste0("i.", cols))]
  if (length(fill0)) setnafill(x, fill = 0L, cols = fill0)
  invisible(x)
}


# 1. Load and Reshape ==================================================

## Read JSON -----------------------------------------------------------
# Read the original JSON without simplifying its nested structure.
patients <- jsonlite::read_json(INPUT_FILE, simplifyVector = FALSE)
patient_ids <- names(patients)

if (is.null(patient_ids) || anyDuplicated(patient_ids)) {
  stop("Patient IDs are missing or duplicated in the input JSON.")
}

message("Patients loaded: ", length(patients))  # 999936

## One row per visit and one row per code ------------------------------
# Each patient has an ordered list of visits; each visit has n codes
# (sex, age, and diagnosis codes). Every visit is kept, including empty ones.
visits <- unlist(patients, recursive = FALSE)

visit_data <- data.table(
  patient_id = rep(patient_ids, lengths(patients)),
  visit_index = unlist(lapply(patients, seq_along), use.names = FALSE),
  n_codes = lengths(visits)
)

# One row per original code occurrence (empty visits have no code rows).
code_data <- data.table(
  patient_id = rep(visit_data$patient_id, times = visit_data$n_codes),
  visit_index = rep(visit_data$visit_index, times = visit_data$n_codes),
  code = trimws(as.character(unlist(visits, recursive = TRUE, use.names = FALSE)))
)

rm(patients, visits)
gc()

setorder(visit_data, patient_id, visit_index)
setorder(code_data, patient_id, visit_index)

## Classify codes ------------------------------------------------------
# 1111 = Male, 2222 = Female, 9000-9120 = Age in years (code - 9000)
code_data[, code_numeric := suppressWarnings(as.integer(code))]

code_data[, code_type := fcase(
  code %in% c("1111", "2222"), "sex",
  !is.na(code_numeric) & code_numeric >= 9000L & code_numeric <= 9120L, "age",
  default = "diagnosis"
)]

code_data[, age_value := fifelse(code_type == "age", code_numeric - 9000L, NA_integer_)]

table(code_data$code_type, useNA = "ifany")


# 2. Patient Sex =======================================================
# If multiple sex codes occur, keep the most frequent code; ties stay NA.
sex_mode <- code_data[code_type == "sex", .N, by = .(patient_id, code)][
  , {top_codes <- code[N == max(N)]; .(sex_code = if (length(top_codes) == 1L) top_codes else NA_character_)},
  by = patient_id
]

sex_data <- code_data[code_type == "sex", .(n_sex_records = .N, n_distinct_sex_codes = uniqueN(code)), by = patient_id]
add_cols(sex_data, sex_mode, on = "patient_id")
sex_data[, sex := fcase(sex_code == "1111", "Male", sex_code == "2222", "Female", default = NA_character_)]

# Merge with the complete patient list; patients without sex codes get 0 records
patient_data <- data.table(patient_id = patient_ids)
add_cols(patient_data, sex_data, on = "patient_id", fill0 = c("n_sex_records", "n_distinct_sex_codes"))

patient_data[, sex_missing := n_sex_records == 0L]
patient_data[, sex_conflict := n_sex_records > 0L & n_distinct_sex_codes > 1L]

table(patient_data$sex, useNA = "always")
# Female   Male   <NA> 
# 295493 649027  55416 

table(conflict = patient_data$sex_conflict)
# FALSE   TRUE 
# 998744   1192  with ties  of sex coding 


# 3. Visit Ages ========================================================

## Observed age --------------------------------------------------------
# If a visit has several age codes, keep the older age as the observed age.
age_data <- code_data[
  code_type == "age",
  .(n_age_codes = .N, age_observed = max(age_value, na.rm = TRUE)),
  by = .(patient_id, visit_index)
]

add_cols(visit_data, age_data, on = c("patient_id", "visit_index"), fill0 = "n_age_codes")

table(multiple_age_codes = visit_data$n_age_codes > 1L)
# FALSE    TRUE 
# 6254594  277086 

## Impute missing ages -------------------------------------------------
# age_observed is kept as recorded; age_imputed is filled for EVERY visit.
# Both neighbours observed: their average (rounded half to even).
# First visit(s): next observed age. Last visit(s): previous observed age.
visit_data[, c("age_before", "age_after") := .(nafill(age_observed, "locf"), nafill(age_observed, "nocb")), by = patient_id]

visit_data[, age_imputed := fcase(
  !is.na(age_observed), as.numeric(age_observed),
  !is.na(age_before) & !is.na(age_after), round((age_before + age_after) / 2),
  !is.na(age_after), as.numeric(age_after),
  !is.na(age_before), as.numeric(age_before),
  default = NA_real_
)]

visit_data[, c("age_before", "age_after") := NULL]
visit_data[, age_was_imputed := is.na(age_observed) & !is.na(age_imputed)]

table(observed = !is.na(visit_data$age_observed), imputed = visit_data$age_was_imputed)
table(age_missing = is.na(visit_data$age_imputed))

## Check decreasing ages -----------------------------------------------
# Age should increase or stay the same across visits; decreases are not corrected.
table(age_change = visit_data[, sign(age_imputed - shift(age_imputed)), by = patient_id]$V1, useNA = "ifany")
# -1 = decrease, 0 = unchanged, 1 = increase, NA = first visit or missing age


# 4. Diagnoses =========================================================

## First appearance only -----------------------------------------------
diagnosis_data <- code_data[code_type == "diagnosis", .(patient_id, visit_index, code)]
rm(code_data)
gc()

table(repeated = duplicated(diagnosis_data, by = c("patient_id", "code")))  # TRUE = dropped
# repeated
# FALSE    TRUE 
# 4552034  343649 

diagnosis_data <- unique(diagnosis_data, by = c("patient_id", "code"))
uniqueN(diagnosis_data$code)  # 81 codes

# Position of each diagnosis within its visit (order stored in the JSON)
diagnosis_data[, diagnosis_order := seq_len(.N), by = .(patient_id, visit_index)]

## Wide visit table ----------------------------------------------------
# diagnosis_1, diagnosis_2, ... follow the order stored in the JSON, which is
# not necessarily a clinical sequence. Every visit is kept.
diagnosis_data[, diagnosis_column := factor(
  paste0("diagnosis_", diagnosis_order),
  levels = paste0("diagnosis_", seq_len(max(diagnosis_order)))
)]

diagnosis_wide <- dcast(diagnosis_data, patient_id + visit_index ~ diagnosis_column, value.var = "code", drop = FALSE)
diagnosis_columns <- setdiff(names(diagnosis_wide), c("patient_id", "visit_index"))

visit_dx_wide <- visit_data[, .(patient_id, visit_index, age_observed, age_imputed, age_was_imputed)]
add_cols(visit_dx_wide, diagnosis_wide, on = c("patient_id", "visit_index"))
rm(diagnosis_wide)

table(rowSums(!is.na(visit_dx_wide[, ..diagnosis_columns])))  # 0 to 15 diagnoses per visit
stopifnot(nrow(visit_dx_wide) == nrow(visit_data))


# 5. Save ==============================================================
# patient_data and visit_dx_wide are linked by patient_id.
saveRDS(patient_data, file.path(OUTPUT_FOLDER, "patient_data.rds"))
saveRDS(visit_dx_wide, file.path(OUTPUT_FOLDER, "visit_dx_wide.rds"))