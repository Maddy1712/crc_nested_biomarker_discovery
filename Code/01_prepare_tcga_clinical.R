###############################################################################
# 01_prepare_tcga_clinical.R
# Run AFTER 00_prepare_data.R and BEFORE crc_revision_pipeline.R.
#
# What it does
#   1. Re-labels every TCGA sample using the GDC sample sheet (Tissue Type and sample code),
#      because the old tumour/normal labels were wrong for some samples.
#   2. Keeps solid-tissue normals (code 11) and ONE primary tumour (code 01) per patient.
#   3. Adds clinical columns: stage, site, histology, age, sex, partial MSI/MMR status.
#   4. Optional: adds tumour purity if you provide a purity file (see PURITY_FILE below).
#
# Put these files in the project folder (or in "raw"):
#   gdc_sample_sheet_*.tsv, clinical_1.tsv (or clinical.tsv), follow_up.tsv
# Output: data/tcga_metadata.csv (used by the main script), data/tcga_metadata_full.csv (audit table)
###############################################################################
if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
library(data.table)

RAW <- if (dir.exists("raw")) "raw" else "."
find_file <- function(pattern) {
  f <- list.files(RAW, pattern = pattern, full.names = TRUE)
  if (!length(f)) stop("No file matching '", pattern, "' in ", normalizePath(RAW))
  f[1]
}
NAS <- c("'--", "", "Not Reported")

## ---- keep a copy of the ORIGINAL labels the first time this script is run ----
old_file <- "data/tcga_metadata_old_labels.csv"
if (!file.exists(old_file)) file.copy("data/tcga_metadata.csv", old_file)
old <- fread(old_file)                                    # columns: sample, condition (old labels)
setnames(old, "condition", "condition_old")

## ---- 1. GDC sample sheet: file UUID -> patient / sample barcode / tissue type ----
ss <- fread(find_file("^gdc_sample_sheet.*\\.tsv$"))
ss <- ss[, .(sample = `File ID`, patient = `Case ID`, barcode = `Sample ID`,
             tissue = `Tissue Type`, preservation = `Preservation Method`)]
m <- merge(old, ss, by = "sample", all.x = TRUE, sort = FALSE)
m[, code := substr(barcode, 14, 15)]                      # 01 primary tumour, 02 recurrent, 06 metastatic, 11 solid normal
m[, condition := fifelse(tissue == "Normal", "Normal", fifelse(tissue == "Tumor", "Tumor", NA_character_))]

cat("\nOLD labels (rows) vs GDC tissue type (columns):\n")
print(table(old = m$condition_old, gdc = m$tissue, useNA = "ifany"))
n_wrong <- m[condition_old == "Tumor" & condition == "Normal", .N]
cat("\n>>", n_wrong, "samples labelled 'Tumor' in the old metadata are NORMAL tissue according to GDC.\n")
cat(">>", m[is.na(tissue), .N], "samples are not in the sample sheet and are dropped.\n")

## ---- 2. choose samples for the main analysis ----
setorder(m, patient, barcode)
m[, use_main := FALSE]
m[condition == "Normal" & code == "11", use_main := TRUE]
first_tumour <- m[condition == "Tumor" & code == "01", .SD[1], by = patient]$sample    # one primary tumour per patient
m[sample %in% first_tumour, use_main := TRUE]

## ---- 3. clinical data ----
clin_file <- if (length(list.files(RAW, pattern = "^clinical_1\\.tsv$"))) find_file("^clinical_1\\.tsv$") else find_file("^clinical\\.tsv$")
cl <- fread(clin_file, na.strings = NAS)
cl <- cl[`project.project_id` %in% c("TCGA-COAD", "TCGA-READ")]
cl <- cl[!duplicated(`cases.submitter_id`)]

stage_raw <- cl$`diagnoses.ajcc_pathologic_stage`
stage <- fifelse(grepl("^Stage [IV]+", stage_raw), sub("^Stage ([IV]+).*", "\\1", stage_raw), NA_character_)
site_raw <- tolower(cl$`diagnoses.tissue_or_organ_of_origin`)
site <- fifelse(grepl("cecum|ascending|hepatic|transverse", site_raw), "Right colon",
        fifelse(grepl("splenic|descending|sigmoid", site_raw) & !grepl("rectosigmoid", site_raw), "Left colon",
        fifelse(grepl("rectosigmoid|rectum", site_raw), "Rectum", NA_character_)))
hist_raw <- cl$`diagnoses.primary_diagnosis`
histology <- fifelse(is.na(hist_raw), NA_character_, fifelse(grepl("mucinous", hist_raw, ignore.case = TRUE), "Mucinous", "Non-mucinous"))
clin <- data.table(patient = cl$`cases.submitter_id`, stage = stage, site = site, histology = histology,
                   age = suppressWarnings(as.numeric(cl$`demographic.age_at_index`)), sex = cl$`demographic.sex_at_birth`)

## ---- partial MSI / mismatch-repair status from follow_up.tsv (about a quarter of patients) ----
fu <- fread(find_file("^follow_up\\.tsv$"), na.strings = NAS)
fu <- fu[`project.project_id` %in% c("TCGA-COAD", "TCGA-READ") & !is.na(`molecular_tests.molecular_test_id`)]
msi_test <- fu[`molecular_tests.laboratory_test` == "Microsatellite Instability",
               .(msi_pos = any(`molecular_tests.test_result` == "Positive", na.rm = TRUE),
                 msi_neg = any(`molecular_tests.test_result` == "Negative", na.rm = TRUE)), by = .(patient = `cases.submitter_id`)]
mmr <- fu[`molecular_tests.molecular_analysis_method` == "IHC",
          .(mmr_loss = any(`molecular_tests.test_result` == "Loss of Expression", na.rm = TRUE),
            mmr_norm = all(`molecular_tests.test_result` == "Normal", na.rm = TRUE)), by = .(patient = `cases.submitter_id`)]
pm <- merge(msi_test, mmr, by = "patient", all = TRUE)
pm[, hi := (msi_pos %in% TRUE) | (mmr_loss %in% TRUE)]
pm[, lo := !hi & ((msi_neg %in% TRUE) | (mmr_norm %in% TRUE))]
pm[, msi := fifelse(hi, "MSI-H/dMMR", fifelse(lo, "MSS/pMMR", NA_character_))]
clin <- merge(clin, pm[, .(patient, msi)], by = "patient", all.x = TRUE)

m <- merge(m, clin, by = "patient", all.x = TRUE, sort = FALSE)

## ---- 4. optional tumour purity ----
# Provide a CSV with columns: barcode, purity   (barcode like TCGA-AA-3956-01A; only the first 15 characters are used).
# Source: Aran et al. 2015 Nature Communications, supplementary purity table (CPE column).
PURITY_FILE <- file.path(RAW, "tcga_purity.csv")
if (file.exists(PURITY_FILE)) {
  pu <- fread(PURITY_FILE); pu[, key := substr(barcode, 1, 15)]; pu <- pu[!duplicated(key), .(key, purity = as.numeric(purity))]
  m[, key := substr(barcode, 1, 15)]; m <- merge(m, pu, by = "key", all.x = TRUE, sort = FALSE); m[, key := NULL]
  cat("Purity added for", m[use_main == TRUE & !is.na(purity), .N], "of", m[use_main == TRUE, .N], "samples.\n")
} else cat("No tcga_purity.csv found: purity analysis will be skipped.\n")

## ---- write outputs ----
fwrite(m, "data/tcga_metadata_full.csv")                    # everything, for your records
use  <- m[use_main == TRUE]
keep <- intersect(c("sample", "condition", "patient", "barcode", "stage", "site", "histology", "msi",
                    "age", "sex", "preservation", "purity"), names(use))
fwrite(use[, ..keep], "data/tcga_metadata.csv")

cat("\nFINAL TCGA analysis set:\n"); print(table(use$condition))
cat("Excluded: ", nrow(m) - nrow(use), "samples (not in sheet, recurrent/metastatic, or extra tumour samples of the same patient)\n")
for (v in c("stage", "site", "histology", "msi")) { cat("\n", v, " (tumours):\n", sep = ""); print(table(use[condition == "Tumor", get(v)], useNA = "ifany")) }
cat("\nDone. Now run crc_revision_pipeline.R\n")
