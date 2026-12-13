###############################################################################
# 00_prepare_data.R
# Converts YOUR original files into the files that crc_revision_pipeline.R expects.
# Run this ONCE, before the main script.
#
# Put your original files in a folder called "raw" inside the project folder
# (or change RAW below):
#   ENA_counts1_cleaned.tsv, ENA_counts2_cleaned.tsv, ENA_counts3.tsv
#   All_Metadata_Combined.csv
#   TCGA_COAD_READ_Merged_Count_Matrix.tsv, TCGA_metadata.csv
#   GSE292858_counts.txt
# It writes everything into the folder "data".
###############################################################################
if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
library(data.table)

RAW <- if (dir.exists("raw")) "raw" else "."     # uses the current folder if there is no "raw" folder
dir.create("data", showWarnings = FALSE)
strip_ver <- function(x) sub("\\.[0-9]+$", "", x)
need_file <- function(f) { p <- file.path(RAW, f); if (!file.exists(p)) stop("File not found: ", p); p }

## ------------------------------------------------------------ ENA (3 cohorts)
read_ena <- function(f) {
  d <- fread(need_file(f)); m <- as.matrix(d[, -1]); rownames(m) <- strip_ver(d[[1]]); m
}
ena <- lapply(c("ENA_counts1_cleaned.tsv", "ENA_counts2_cleaned.tsv", "ENA_counts3.tsv"), read_ena)
genes <- Reduce(intersect, lapply(ena, rownames))
ena_counts <- do.call(cbind, lapply(ena, function(m) m[genes, , drop = FALSE]))

meta <- fread(need_file("All_Metadata_Combined.csv"))           # Sample_ID, Condition, Cohort
meta <- meta[Cohort %in% c("ENA1", "ENA2", "ENA3") & Sample_ID %in% colnames(ena_counts)]
stopifnot(all(meta$Condition %in% c("Normal", "Tumor")), !anyDuplicated(meta$Sample_ID))
ena_counts <- ena_counts[, meta$Sample_ID]
cat("ENA:", nrow(ena_counts), "genes x", ncol(ena_counts), "samples\n")
print(table(meta$Cohort, meta$Condition))

fwrite(as.data.table(ena_counts, keep.rownames = "gene_id"), "data/ena_counts.csv")
fwrite(data.table(sample = meta$Sample_ID, cohort = meta$Cohort, condition = meta$Condition), "data/ena_metadata.csv")

## ----------------------------------------------------------------------- TCGA
tg <- fread(need_file("TCGA_COAD_READ_Merged_Count_Matrix.tsv"))   # gene_id, gene_name, then samples
sample_cols <- setdiff(names(tg), c("gene_id", "gene_name"))
tcga_counts <- as.matrix(tg[, ..sample_cols]); rownames(tcga_counts) <- strip_ver(tg$gene_id)
gene_map <- unique(data.table(ensembl_id = strip_ver(tg$gene_id), symbol = tg$gene_name), by = "ensembl_id")

tm <- fread(need_file("TCGA_metadata.csv"))                        # Sample_ID, Sample_Type
tm <- tm[Sample_ID %in% colnames(tcga_counts)]
stopifnot(all(tm$Sample_Type %in% c("Normal", "Tumor")))
tcga_counts <- tcga_counts[, tm$Sample_ID]
cat("TCGA:", nrow(tcga_counts), "genes x", ncol(tcga_counts), "samples\n"); print(table(tm$Sample_Type))

fwrite(as.data.table(tcga_counts, keep.rownames = "gene_id"), "data/tcga_counts.csv")
fwrite(data.table(sample = tm$Sample_ID, condition = tm$Sample_Type), "data/tcga_metadata.csv")
fwrite(gene_map, "data/gene_map.csv")

## ------------------------------------------- GSE292858 (extra external cohort)
# This matrix is already normalised (all samples have the same total, values look like TPM),
# gene symbols are row names. It is log2(x + 1)-transformed here and treated as "log_expr".
g <- fread(need_file("GSE292858_counts.txt")); setnames(g, 1, "gene")
gm <- as.matrix(g[, -1]); rownames(gm) <- g$gene
stopifnot(!anyDuplicated(rownames(gm)))
s   <- colnames(gm)
tum <- grepl("core|Inv", s) | grepl("T$", s)                       # tumour (incl. core / invasive-front biopsies)
nor <- grepl("N(_[0-9]+)?$", s) & !tum                             # matched normal mucosa
stopifnot(all(tum | nor), !any(tum & nor))
cat("GSE292858:", sum(nor), "normal,", sum(tum), "tumour (expected 34 and 39)\n")
fwrite(as.data.table(log2(gm + 1), keep.rownames = "gene"), "data/GSE292858_expr.csv")
fwrite(data.table(sample = s, condition = ifelse(tum, "Tumor", "Normal")), "data/GSE292858_meta.csv")

cat("\nDone. Files written to the 'data' folder. Now run crc_revision_pipeline.R\n")
