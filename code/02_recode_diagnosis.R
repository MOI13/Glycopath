# 02_recode_diagnoses.R
# Purpose: Label diagnosis codes, define the diabetes baseline, and build the
#          endpoint table (six outcomes) from the 01 outputs (patient_data,
#          visit_dx_wide).
#
# Key decisions:
# - Codes are padded to 4 digits (401 -> 0401) to match the BPS code list.
#   Diabetes = 0401. Labels corrected: 1101 = chronic liver disease except
#   cirrhosis, 0911 = acquired valvular heart disease.
# - Outcomes (six): small-vessel composite (retinopathy 0703 or CKD 1401),
#   large-vessel composite (ischemic heart disease 0910 or amputation 1999),
#   and each of the four endpoints alone. An event is the first record of any
#   code in the outcome after the first diabetes visit. All other diagnoses,
#   including the other endpoints, are comorbidities (candidate predictors).
# - Amputation is grouped as large-vessel because it is driven mainly by
#   peripheral arterial disease (it also involves neuropathy).
# - Baseline = first diabetes visit, the single prediction time. Timing per
#   outcome: prevalent = any outcome code at or before baseline (excluded from
#   that outcome's analysis); after_dm = event; none = no outcome code recorded.
# - Time = age at first outcome record (or last visit) - age at baseline;
#   same-age events at a later visit = 0.5 y. first_endpoint names the
#   endpoint(s) recorded at the event visit.
# - Last visit (end of follow-up without an event) = the patient's final visit
#   of any type (with new diagnoses, repeats only, age only, or empty), using
#   its observed or imputed age. Empty last visits copy the previous age, so
#   they never extend follow-up.
# - Age is the time scale for analysis: follow-up starts at dm_age and ends at
#   end_age (= dm_age + time), e.g. Surv(dm_age, end_age, event).
# - diagnosis_labelled keeps code4 (4-digit code) and label_en (corrected
#   English name) only.

# 0. Setup ===============================================================
rm(list = ls())
gc()

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table)

DATA_FOLDER <- "data/clean/"
CODEBOOK_FILE <- "data/raw/BPS_pathologies_gen3.csv"

DIABETES_CODE <- "0401"
ENDPOINT_CODES <- c(retinopathy = "0703", ckd = "1401", ihd = "0910", amputation = "1999")

OUTCOMES <- list(
  small_vessel = c("0703", "1401"),  # retinopathy, CKD
  large_vessel = c("0910", "1999"),  # ischemic heart disease, amputation
  retinopathy = "0703", ckd = "1401", ihd = "0910", amputation = "1999"
)

# Add the non-key columns of y to x by reference (left join), keeping the row order of x.
add_cols <- function(x, y, on) {
  cols <- setdiff(names(y), on)
  x[y, on = on, (cols) := mget(paste0("i.", cols))]
  invisible(x)
}


# 1. Load ================================================================
patient_data <- readRDS(file.path(DATA_FOLDER, "patient_data.rds"))
visit_dx_wide <- readRDS(file.path(DATA_FOLDER, "visit_dx_wide.rds"))

codebook <- fread(CODEBOOK_FILE, colClasses = "character", encoding = "UTF-8")
setnames(codebook, c("code4", "label_es", "label_en"))
codebook[code4 == "1101", label_en := "Chronic liver disease except cirrhosis"]
codebook[code4 == "0911", label_en := "Acquired valvular heart disease"]


# 2. Diagnosis Table ======================================================
# One row per patient and diagnosis (first appearance) with the visit age.

diagnosis_data <- melt(
  visit_dx_wide,
  id.vars = c("patient_id", "visit_index", "age_imputed"),
  measure.vars = patterns("^diagnosis_"),
  value.name = "code", na.rm = TRUE
)[, variable := NULL]

setorder(diagnosis_data, patient_id, visit_index)

diagnosis_data[, code4 := formatC(as.integer(code), width = 4, flag = "0")]
diagnosis_data[, code := NULL]
add_cols(diagnosis_data, codebook[, .(code4, label_en)], on = "code4")

table(labelled = !is.na(diagnosis_data$label_en))      # all TRUE expected
setdiff(unique(diagnosis_data$code4), codebook$code4)  # codes missing from the code list


# 3. Diabetes Baseline ====================================================
baseline <- diagnosis_data[code4 == DIABETES_CODE, .(patient_id, dm_visit = visit_index, dm_age = age_imputed)]
last_age <- visit_dx_wide[!is.na(age_imputed), .(last_age = last(age_imputed)), by = patient_id]

patient_baseline <- patient_data[, .(patient_id, sex)]
add_cols(patient_baseline, baseline, on = "patient_id")
add_cols(patient_baseline, last_age, on = "patient_id")
patient_baseline[, has_dm := !is.na(dm_visit)]

table(has_dm = patient_baseline$has_dm)  # FALSE expected about 5841


# 4. Endpoint Table =======================================================
# One row per patient with a diabetes baseline and per outcome.

base <- patient_baseline[has_dm & !is.na(dm_age) & !is.na(last_age)]

## All endpoint records with the patient's baseline visit ---------------
endpoint_dx <- diagnosis_data[
  code4 %in% ENDPOINT_CODES,
  .(patient_id, code4, endpoint = names(ENDPOINT_CODES)[match(code4, ENDPOINT_CODES)],
    endpoint_visit = visit_index, endpoint_age = age_imputed)
]
endpoint_dx[base, on = "patient_id", dm_visit := i.dm_visit]
endpoint_dx <- endpoint_dx[!is.na(dm_visit)]

## Timing for one outcome (a set of endpoint codes) ---------------------
build_outcome <- function(outcome_name, codes) {
  dx <- endpoint_dx[code4 %in% codes]
  
  # Prevalent: any outcome code at or before the first diabetes visit
  prevalent_ids <- dx[endpoint_visit <= dm_visit, unique(patient_id)]
  
  # First outcome record after baseline (ties: all endpoints at that visit)
  after <- dx[endpoint_visit > dm_visit]
  after[, first_visit := min(endpoint_visit), by = patient_id]
  first_after <- after[
    endpoint_visit == first_visit,
    .(endpoint_visit = first(endpoint_visit), endpoint_age = first(endpoint_age),
      first_endpoint = paste(sort(endpoint), collapse = " + ")),
    by = patient_id
  ]
  
  out <- base[, .(patient_id, outcome = outcome_name, sex, dm_visit, dm_age, last_age)]
  add_cols(out, first_after, on = "patient_id")
  out[, timing := fcase(
    patient_id %chin% prevalent_ids, "prevalent",
    !is.na(endpoint_visit), "after_dm",
    default = "none"
  )]
  out
}

endpoint_data <- rbindlist(Map(build_outcome, names(OUTCOMES), OUTCOMES))

## Event, follow-up time, and eligibility -------------------------------
endpoint_data[, event := as.integer(timing == "after_dm")]
endpoint_data[, time := fifelse(event == 1L, endpoint_age, last_age) - dm_age]
endpoint_data[event == 1L & time == 0, time := 0.5]  # same age, later visit
endpoint_data[, end_age := dm_age + time]            # exit age on the age time scale
endpoint_data[, eligible := timing != "prevalent" & !is.na(time) & time > 0]

table(outcome = endpoint_data$outcome, timing = endpoint_data$timing)
table(outcome = endpoint_data[eligible == TRUE, outcome], event = endpoint_data[eligible == TRUE, event])


# 5. Save ================================================================
saveRDS(diagnosis_data, file.path(DATA_FOLDER, "diagnosis_labelled.rds"))
saveRDS(patient_baseline, file.path(DATA_FOLDER, "patient_baseline.rds"))
saveRDS(endpoint_data, file.path(DATA_FOLDER, "endpoint_data.rds"))