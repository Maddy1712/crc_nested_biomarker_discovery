SUPPLEMENTARY PACKAGE - CRC tumor-normal transcriptomic panel
Manuscript: Leakage-controlled repeated nested cross-validation identifies a compact eight-gene transcriptomic panel
for colorectal tumor-normal tissue classification across independent RNA-seq cohorts

SUPPLEMENTARY FILES (data)
S-File 1  Supplementary_File_1_Sample_metadata.xlsx
          Sheets: ENA_samples (221), TCGA_samples (701 GDC files with verified labels, inclusion flag, exclusion reason,
          clinical annotation), TCGA_label_corrections (30 relabeled + 3 unmatched files), GSE292858_samples (73).
          Cited in: Methods 2.1.
S-File 2  Supplementary_File_2_DESeq2_ENA_tumor_vs_normal.xlsx
          Cohort-adjusted DESeq2, tumor vs normal, 221 ENA samples (3,666 DEGs). Cited in: Results 3.2.
S-File 3  Supplementary_File_3_Selection_frequency_and_internal_validation.xlsx
          Selection frequencies (167 genes), nested CV AUC, naive vs nested, permuted labels, DeLong baselines, LOCO,
          single-gene replication, panel-size curve. Cited in: Results 3.3-3.7, 3.9.
S-File 4  Supplementary_File_4_External_validation_and_sensitivity.xlsx
          Core and extended panel external validation, TCGA subgroups by model, misclassified samples, paired analysis,
          1,525 ENA-vs-TCGA discordant genes, patient accounting, cluster bootstrap, one-tumor-per-patient, per-sample
          normalization, threshold sensitivity, calibration, per-cohort correlations, LINC00592/KRT80 evidence.
          Cited in: Results 3.1, 3.8, 3.11.

SUPPLEMENTARY TABLES
Supplementary_Tables_S1-S5.docx
  S1  Classifier and Elastic Net settings                      (Methods 2.8)
  S2  Cohort-level data sources, processing and annotation
  S3  Confusion counts, balanced accuracy and MCC, external cohorts   (Results 3.8)
  S4  Correlations among the core genes per cohort             (Results 3.4)
  S5  Panel composition and performance across thresholds      (Results 3.11)

SUPPLEMENTARY FIGURES (Supplementary_Figures/)
  S1  Supplementary_Figure_S1_core_gene_correlations.png    Per-cohort correlation matrices of the 8 core genes
  S2  Supplementary_Figure_S2_threshold_sensitivity.png     AUC across selection-frequency thresholds
  S3  Supplementary_Figure_S3_external_calibration.png      Binned calibration, ridge LR and SVM, TCGA and GSE292858

CODE (Code/) - run in this order from the project folder
  00_prepare_data.R, 01_prepare_tcga_clinical.R, crc_revision_pipeline.R (set QUICK <- FALSE),
  02_tcga_tiers_and_subgroups.R, 03_reviewer_sensitivity_analyses.R, make_manuscript_figures.R

NOTES
- Gene identifiers are Ensembl gene IDs without version numbers; symbols from the GDC annotation.
- Tumor is the positive class; thresholds are 0.5 unless stated.
- ENA sample labels come from public metadata and were not independently verified; TCGA labels were re-derived from the
  GDC sample sheet; GSE292858 labels were derived from sample names and agree with GEO metadata.
- Figures here were drawn from the result tables; make_manuscript_figures.R regenerates equivalent figures in R.
