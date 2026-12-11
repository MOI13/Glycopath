# 03_table1.R
# Purpose: Table 1 for each outcome - patients with vs without the outcome
#          during follow-up, compared on age, sex, and comorbidities recorded
#          at or before the first diabetes record.
#
# Inputs (data/clean/): diagnosis_labelled.rds, endpoint_data.rds (from 02)
# Output (output/tables/): table1.docx (six tables), table1.rds
#
# Key decisions:
# - Six tables: first the two composites, small-vessel (retinopathy or CKD)
#   and large-vessel (ischemic heart disease or amputation), then one table per
#   endpoint (retinopathy, CKD, ischemic heart disease, amputation).
# - Each table uses that outcome's eligible patients from 02 (outcome not
#   recorded at or before baseline, follow-up > 0) with known sex. Patients
#   with missing or conflicting sex (sex = NA) are excluded here and in later
#   analyses; they stay in the 01 and 02 outputs.
# - Age is the time scale: patients enter at age at first diabetes record and
#   leave at the outcome or last age.


# 0. Setup ===============================================================
rm(list = ls())
gc()

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, gtsummary, flextable, officer)

DATA_FOLDER <- "data/clean/"
TABLE_FOLDER <- "output/tables/"
dir.create(TABLE_FOLDER, recursive = TRUE, showWarnings = FALSE)

DIABETES_CODE <- "0401"

OUTCOMES <- list(
  small_vessel = c("0703", "1401"),  # retinopathy, CKD
  large_vessel = c("0910", "1999"),  # ischemic heart disease, amputation
  retinopathy = "0703", ckd = "1401", ihd = "0910", amputation = "1999"
)

OUTCOME_NAMES <- c(
  small_vessel = "Small-vessel complication (retinopathy or CKD)",
  large_vessel = "Large-vessel complication (ischemic heart disease or amputation)",
  retinopathy = "Retinopathy", ckd = "Chronic kidney disease",
  ihd = "Ischemic heart disease", amputation = "Amputation"
)


# 1. Load ================================================================
diagnosis_data <- readRDS(file.path(DATA_FOLDER, "diagnosis_labelled.rds"))
endpoint_data <- readRDS(file.path(DATA_FOLDER, "endpoint_data.rds"))

# Patients with missing or conflicting sex are excluded from all tables
table(sex_known = !is.na(endpoint_data[outcome == "small_vessel", sex]))


# 2. Diagnoses at or before the First Diabetes Visit ====================
dm_visits <- unique(endpoint_data[, .(patient_id, dm_visit)])

baseline_dx <- diagnosis_data[code4 != DIABETES_CODE]
baseline_dx[dm_visits, on = "patient_id", dm_visit := i.dm_visit]
baseline_dx <- baseline_dx[!is.na(dm_visit) & visit_index <= dm_visit]
baseline_dx[, dx_column := paste0("dx_", code4)]

# One count column per diagnosis (converted to TRUE/FALSE per table),
# ordered from most to least frequent
dx_order <- baseline_dx[, .N, by = dx_column][order(-N), dx_column]
dx_wide <- dcast(baseline_dx, patient_id ~ dx_column, fun.aggregate = length, value.var = "code4")

# Row labels: English names from the code list
dx_labels <- unique(baseline_dx[, .(dx_column, label_en)])
LABELS <- c(
  list(dm_age = "Age at first diabetes record, years",
       end_age = "Age at outcome or end of follow-up, years",
       sex = "Sex"),
  setNames(as.list(dx_labels$label_en), dx_labels$dx_column)
)


# 3. Table 1 per Outcome =================================================
table_outcome <- function(outcome_name) {
  dat <- endpoint_data[
    outcome == outcome_name & eligible == TRUE & !is.na(sex),
    .(patient_id, status = factor(event, levels = 0:1, labels = c("No event", "Event")),
      dm_age, end_age, sex = factor(sex, levels = c("Female", "Male")))
  ]
  dat <- merge(dat, dx_wide, by = "patient_id", all.x = TRUE)
  
  # Comorbidity columns, minus this outcome's own codes
  dx_cols <- setdiff(intersect(dx_order, names(dat)), paste0("dx_", OUTCOMES[[outcome_name]]))
  dat[, (dx_cols) := lapply(.SD, function(x) !is.na(x) & x > 0), .SDcols = dx_cols]
  dat <- dat[, c("status", "dm_age", "end_age", "sex", dx_cols), with = FALSE]
  
  tbl_summary(
    dat,
    by = status,
    percent = "row",
    statistic = all_continuous() ~ "{median} ({p25}, {p75})",
    label = LABELS[intersect(names(LABELS), names(dat))],
    missing = "no"
  ) |>
    modify_header(label ~ "**Characteristic**")
}

table1 <- lapply(names(OUTCOMES), table_outcome)
names(table1) <- OUTCOME_NAMES

table(outcome = endpoint_data[eligible == TRUE & !is.na(sex), outcome],
      event = endpoint_data[eligible == TRUE & !is.na(sex), event])


# 4. Save ================================================================
format_table <- function(tbl) {
  as_flex_table(tbl) |>
    fontsize(size = 9, part = "all") |>
    padding(padding.top = 1, padding.bottom = 1, part = "all") |>
    width(j = 1, width = 3.7) |>
    width(j = 2:3, width = 1.4) |>
    set_table_properties(layout = "fixed")
}

doc <- read_docx() |>
  body_set_default_section(prop_section(
    page_size = page_size(width = 8.5, height = 11, orient = "portrait"),
    page_margins = page_mar(top = 1, bottom = 1, left = 1, right = 1)
  ))

for (i in seq_along(table1)) {
  doc <- doc |>
    body_add_par(names(table1)[i], style = "heading 2") |>
    body_add_flextable(format_table(table1[[i]]))
  if (i < length(table1)) doc <- body_add_break(doc)
}

saveRDS(table1, file.path(TABLE_FOLDER, "table1.rds"))
print(doc, target = file.path(TABLE_FOLDER, "table1.docx"))