###############################################################################
# make_manuscript_figures.R
# Generates ALL manuscript figures in one run (PNG 300 dpi + PDF) in the folder "figures".
#
# Run from the project folder AFTER:
#   00_prepare_data.R, 01_prepare_tcga_clinical.R, crc_revision_pipeline.R (QUICK <- FALSE),
#   02_tcga_tiers_and_subgroups.R
# Optional: 03_reviewer_sensitivity_analyses.R  (adds supplementary Figures S2 and S3)
#
# Inputs  (read from "results" and "data"):
#   results/step3_selection_frequency.csv, step3_nested_cv_auc.csv, step4_naive_vs_nested_auc.csv,
#   results/step4_permutation_check.csv, step6_loco.csv, step7_panel_gene_replication.csv,
#   results/step8_panel_size_curve.csv, step11_tiers_external_validation.csv,
#   results/step11_tcga_subgroup_sensitivity_by_model.csv
#   data/ena_metadata.csv, tcga_metadata.csv, GSE292858_meta.csv  (+ count/expression files for PCA and correlations)
#
# Output: Figure1_workflow, Figure2_cohorts_pca, Figure3_selection_frequency, Figure4_leakage,
#         Figure5_performance, Figure6_genes_panel_size, Figure7_subgroups,
#         FigureS1_correlations (+ FigureS2_threshold_sensitivity, FigureS3_calibration if step12 files exist)
###############################################################################
for (p in c("ggplot2", "patchwork", "data.table")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(data.table) })

RES <- "results"; DAT <- "data"; OUTF <- "figures"
dir.create(OUTF, showWarnings = FALSE)

## ------------------------------------------------------------------ helpers
rd <- function(f, ...) {
  p <- file.path(RES, f)
  if (!file.exists(p)) stop("Missing result file: ", p, call. = FALSE)
  read.csv(p, check.names = FALSE, ...)
}
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUTF, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(OUTF, paste0(name, ".pdf")), p, width = w, height = h, device = "pdf")
  cat("saved", name, "\n")
}
strip_ver <- function(x) sub("\\.[0-9]+$", "", x)
MODEL_NAMES <- c(ridge = "Ridge LR", svm = "SVM", rf = "RF", xgb = "XGBoost", knn = "KNN",
                 score = "Panel score", single = "Best single gene")
COL <- c(core = "#1b6ca8", ext = "#7fb3d5", oth = "#c9c9c9", normal = "#2e86c1", tumor = "#c0392b", naive = "#e67e22")
MODEL_COL <- c(ridge = "#1b6ca8", svm = "#e67e22", rf = "#1e8449", xgb = "#7d3c98", knn = "#c0392b")
theme_ms <- function() theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 9.5, hjust = 0), axis.text = element_text(colour = "black"),
        legend.key.size = unit(3.5, "mm"), legend.title = element_blank())
tag <- function(x) labs(title = x)

freq <- rd("step3_selection_frequency.csv")                      # ensembl_id, symbol, freq
freq <- freq[order(-freq$freq), ]
core_genes <- freq$symbol[freq$freq >= 0.80]; ext_genes <- freq$symbol[freq$freq >= 0.60]

## ------------------------------------------------------------ Figure 1: workflow
box <- function(x, y, w, h, label, fill, border, size = 2.4)
  list(annotate("rect", xmin = x, xmax = x + w, ymin = y, ymax = y + h, fill = fill, colour = border, linewidth = 0.5),
       annotate("text", x = x + w / 2, y = y + h / 2, label = label, size = size, lineheight = 1.05))
arr <- function(x1, y1, x2, y2)
  annotate("segment", x = x1, y = y1, xend = x2, yend = y2, linewidth = 0.4, colour = "#444444",
           arrow = arrow(length = unit(1.7, "mm"), type = "closed"))
OR <- c("#fdf2e9", "#d35400"); BL <- c("#eaf2f8", "#1b6ca8"); GR <- c("#eafaf1", "#1e8449"); PU <- c("#f5eef8", "#7d3c98")
L <- c(
  box(2, 50, 21, 10, "Development data\n3 ENA cohorts\n221 samples\n(103 N / 118 T)", OR[1], OR[2]),
  box(28, 50, 22, 10, "Preprocessing\nHISAT2, featureCounts\nTMM log2CPM\n(label-free)", BL[1], BL[2]),
  box(74, 50, 24, 10, "Independent data\n(not used for selection\nor training)\nTCGA 51 N / 621 T\nGSE292858 34 N / 39 T", OR[1], OR[2], 2.2),
  list(arr(23.5, 55, 27.5, 55)),
  box(2, 22, 48, 22, "", BL[1], BL[2]),
  list(annotate("text", x = 26, y = 41.6, label = "Repeated nested cross-validation", fontface = "bold", colour = BL[2], size = 2.9),
       annotate("text", x = 26, y = 39.2, label = "10 repeats x stratified 5-fold = 50 outer training sets", colour = BL[2], size = 2.3)),
  box(4.5, 24.5, 20, 12, "Training samples only:\nexpression filter\nlimma-voom DE\n(top 500 genes)\nElastic Net (inner CV)", BL[1], BL[2], 2.2),
  box(27.5, 24.5, 20, 12, "Standardize on\ntraining data\n5 classifiers,\npanel score and\nbest single gene", BL[1], BL[2], 2.2),
  list(arr(24.8, 30.5, 27.3, 30.5), arr(39, 49.6, 39, 44.6)),
  box(55, 28, 17, 14, "Selection frequency\nover 50 fits\ncore >= 80%\nextended >= 60%", GR[1], GR[2], 2.2),
  list(arr(50.4, 35, 54.6, 35)),
  box(77, 22, 21, 22, "Locked external\nvalidation\n(trained on all ENA,\nno refitting)\n\nLOCO, TCGA,\nGSE292858\nclinical subgroups", GR[1], GR[2], 2.2),
  list(arr(72.4, 35, 76.6, 35), arr(86, 49.6, 86, 44.6)),
  box(2, 4, 48, 12, "Leakage experiments\nnaive versus nested CV; permuted labels", PU[1], PU[2], 2.3),
  list(arr(26, 21.6, 26, 16.6)),
  box(77, 4, 21, 12, "Baselines and tests\nDeLong, exact binomial CI", PU[1], PU[2], 2.2),
  list(arr(87.5, 21.6, 87.5, 16.6)))
f1 <- ggplot() + coord_cartesian(xlim = c(0, 100), ylim = c(0, 64), expand = FALSE) + theme_void() + L
save_fig(f1, "Figure1_workflow", 7.2, 4.6)

## ------------------------------------------------- Figure 2: cohorts + PCA
em <- read.csv(file.path(DAT, "ena_metadata.csv")); tm <- read.csv(file.path(DAT, "tcga_metadata.csv"))
gm <- read.csv(file.path(DAT, "GSE292858_meta.csv"))
comp <- rbind(
  data.frame(cohort = em$cohort, condition = em$condition),
  data.frame(cohort = "TCGA", condition = tm$condition),
  data.frame(cohort = "GSE292858", condition = gm$condition))
comp$cohort <- factor(comp$cohort, levels = c("ENA1", "ENA2", "ENA3", "TCGA", "GSE292858"))
cnt <- as.data.frame(table(cohort = comp$cohort, condition = comp$condition))
lab <- do.call(rbind, lapply(split(cnt, cnt$cohort), function(d)
  data.frame(cohort = d$cohort[1], tot = sum(d$Freq),
             txt = paste0(d$Freq[d$condition == "Normal"], "/", d$Freq[d$condition == "Tumor"]))))
f2a <- ggplot(cnt, aes(cohort, Freq, fill = condition)) + geom_col(width = 0.75) +
  geom_text(data = lab, aes(cohort, tot + 18, label = txt), inherit.aes = FALSE, size = 2.6) +
  scale_fill_manual(values = c(Normal = COL[["normal"]], Tumor = COL[["tumor"]])) +
  labs(x = NULL, y = "Samples", title = "A  Cohort composition (N/T)") + theme_ms() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

pca_plot <- NULL
need <- file.path(DAT, c("ena_counts.csv", "tcga_counts.csv"))
if (all(file.exists(need)) && requireNamespace("edgeR", quietly = TRUE)) {
  read_counts <- function(f) { d <- fread(f); m <- as.matrix(d[, -1]); rownames(m) <- strip_ver(d[[1]]); rowsum(m, rownames(m)) }
  logcpm_tmm <- function(m) edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(m)), log = TRUE, prior.count = 1)
  ena <- read_counts(need[1]); tc <- read_counts(need[2])
  ena <- ena[, em$sample]; tc <- tc[, tm$sample]
  cg <- intersect(rownames(ena), rownames(tc))
  comb <- cbind(logcpm_tmm(ena[cg, ]), logcpm_tmm(tc[cg, ]))
  vg <- order(apply(comb, 1, var), decreasing = TRUE)[1:1000]
  pc <- prcomp(t(comb[vg, ]), scale. = TRUE); ve <- summary(pc)$importance[2, 1:2] * 100
  pdf_ <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                     dataset = c(as.character(em$cohort), rep("TCGA", nrow(tm))),
                     condition = c(em$condition, tm$condition))
  pca_plot <- ggplot(pdf_, aes(PC1, PC2, colour = dataset, shape = condition)) + geom_point(size = 1.1, alpha = 0.8, stroke = 0.5) +
    scale_shape_manual(values = c(Normal = 1, Tumor = 16)) +
    scale_colour_manual(values = c(ENA1 = "black", ENA2 = "#e0526c", ENA3 = "#4cc04c", TCGA = "#1f8fe5")) +
    labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
         title = "B  PCA, 1,000 most variable genes") + theme_ms()
} else message("PCA skipped (data/ena_counts.csv or tcga_counts.csv or edgeR not available).")
f2 <- if (is.null(pca_plot)) f2a else (f2a | pca_plot) + plot_layout(widths = c(1, 1.25))
save_fig(f2, "Figure2_cohorts_pca", 7.2, 3.4)

## ------------------------------------------- Figure 3: selection frequency
top <- head(freq, 20); top$symbol <- factor(top$symbol, levels = rev(top$symbol))
top$tier <- ifelse(top$freq >= 0.8, "Core (>= 0.80)", ifelse(top$freq >= 0.6, "Extended (>= 0.60)", "Below 0.60"))
f3a <- ggplot(top, aes(freq, symbol, fill = tier)) + geom_col(width = 0.8) +
  geom_vline(xintercept = c(0.6, 0.8), linetype = "dashed", linewidth = 0.3) +
  scale_fill_manual(values = c("Core (>= 0.80)" = COL[["core"]], "Extended (>= 0.60)" = COL[["ext"]], "Below 0.60" = COL[["oth"]])) +
  scale_x_continuous(limits = c(0, 1.02), expand = c(0, 0)) +
  labs(x = "Selection frequency (50 outer training sets)", y = NULL, title = "A  Top 20 genes") + theme_ms() +
  theme(axis.text.y = element_text(size = 7), legend.position = "bottom")
f3b <- ggplot(freq, aes(freq)) + geom_histogram(binwidth = 0.1, boundary = 0, fill = "#8e9aaf", colour = "white") +
  labs(x = "Selection frequency", y = "Number of genes", title = sprintf("B  All %d genes ever selected", nrow(freq))) + theme_ms()
save_fig(f3a + f3b + plot_layout(widths = c(1.5, 1)), "Figure3_selection_frequency", 7.2, 3.6)

## --------------------------------------------------- Figure 4: leakage
nv <- read.csv(file.path(RES, "step4_naive_vs_nested_auc.csv"), row.names = 1, check.names = FALSE)
ms <- c("ridge", "svm", "rf", "xgb", "knn", "score", "single")
d4 <- rbind(data.frame(model = ms, auc = as.numeric(nv["nested_CV", ms]), approach = "Nested (selection inside training folds)"),
            data.frame(model = ms, auc = as.numeric(nv["naive_CV", ms]), approach = "Naive (genes chosen on all samples)"))
d4$model <- factor(MODEL_NAMES[d4$model], levels = MODEL_NAMES[ms])
f4a <- ggplot(d4, aes(model, auc, fill = approach)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_text(aes(label = sprintf("%.3f", auc)), position = position_dodge(0.8), angle = 90, hjust = -0.15, size = 2) +
  coord_cartesian(ylim = c(0.93, 1.03)) + scale_y_continuous(breaks = seq(0.93, 1, 0.01)) +
  scale_fill_manual(values = c("Nested (selection inside training folds)" = COL[["core"]], "Naive (genes chosen on all samples)" = COL[["naive"]])) +
  labs(x = NULL, y = "Cross-validated AUC (real labels)", title = "A  Real labels") + theme_ms() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "inside", legend.position.inside = c(0.02, 0.99), legend.justification = c(0, 1))
pm <- read.csv(file.path(RES, "step4_permutation_check.csv"))
d4b <- rbind(data.frame(approach = "Nested", auc = pm$nested), data.frame(approach = "Naive", auc = pm$naive))
d4b$approach <- factor(d4b$approach, levels = c("Nested", "Naive"))
f4b <- ggplot(d4b, aes(approach, auc, colour = approach)) + geom_jitter(width = 0.08, height = 0, size = 1.8) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, colour = "black", linewidth = 0.3) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = c(Nested = COL[["core"]], Naive = COL[["naive"]]), guide = "none") +
  labs(x = NULL, y = "AUC with permuted labels (ridge)", title = "B  Permuted labels") + theme_ms()
save_fig(f4a + f4b + plot_layout(widths = c(1.6, 1)), "Figure4_leakage", 7.2, 3.4)

## ------------------------------------------------ Figure 5: performance heatmap
nested <- rd("step3_nested_cv_auc.csv"); rownames(nested) <- nested$model
loco <- rd("step6_loco.csv"); loco_m <- tapply(loco$auc, loco$model, mean)
ext <- rd("step11_tiers_external_validation.csv"); ext <- ext[ext$tier == "core", ]
tcx <- ext[ext$dataset == "TCGA" & ext$scale == "train", ]; gs <- ext[ext$dataset == "GSE292858" & ext$scale == "cohort", ]
rows5 <- ms
d5 <- do.call(rbind, lapply(rows5, function(m) data.frame(
  model = m, level = c("Nested CV\n(ENA, 10x5-fold)", "Leave-one-\ncohort-out", "TCGA\n(51 N / 621 T)", "GSE292858\n(34 N / 39 T)"),
  auc = c(nested[m, "mean"], loco_m[[m]], tcx$auc[tcx$model == m], gs$auc[gs$model == m]))))
d5$level <- factor(d5$level, levels = unique(d5$level)); d5$model <- factor(MODEL_NAMES[d5$model], levels = rev(MODEL_NAMES[rows5]))
f5 <- ggplot(d5, aes(level, model, fill = auc)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.3f", auc), colour = auc > 0.985), size = 2.7) +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "black"), guide = "none") +
  scale_fill_gradient(low = "#eaf2f8", high = "#08306b", limits = c(0.93, 1), name = "AUC") +
  labs(x = NULL, y = NULL) + theme_ms() + theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.title = element_text())
save_fig(f5, "Figure5_performance", 5.8, 3.3)

## ---------------------------------- Figure 6: gene replication + panel size
rep <- rd("step7_panel_gene_replication.csv")
ord <- head(freq$symbol, 13)
d6 <- expand.grid(symbol = ord, dataset = c("ENA", "TCGA", "GSE292858"), stringsAsFactors = FALSE)
d6$auc <- mapply(function(s, d) { v <- rep$auc[rep$symbol == s & rep$dataset == d]; if (length(v)) v[1] else NA_real_ }, d6$symbol, d6$dataset)
fq <- setNames(freq$freq, freq$symbol)
d6$label <- factor(sprintf("%s (%.2f)", d6$symbol, fq[d6$symbol]), levels = rev(sprintf("%s (%.2f)", ord, fq[ord])))
d6$dataset <- factor(d6$dataset, levels = c("ENA", "TCGA", "GSE292858"))
f6a <- ggplot(d6, aes(dataset, label, fill = auc)) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(is.na(auc), "n/a", sprintf("%.3f", auc)), colour = !is.na(auc) & auc > 0.96), size = 2.4) +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "black"), guide = "none") +
  scale_fill_gradient(low = "#eaf2f8", high = "#08306b", limits = c(0.8, 1), na.value = "white", name = "AUC") +
  geom_hline(yintercept = length(ord) - sum(freq$freq >= 0.8) + 0.5, linewidth = 0.6) +
  labs(x = NULL, y = NULL, title = "A  Single-gene AUC (selection frequency)") + theme_ms() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.title = element_text())
sz <- rd("step8_panel_size_curve.csv")
f6b <- ggplot(sz, aes(k, tcga_auc)) + geom_line(colour = COL[["core"]]) + geom_point(colour = COL[["core"]], size = 1.6) +
  geom_vline(xintercept = sum(freq$freq >= 0.8), linetype = "dashed", colour = "grey40") +
  annotate("text", x = sum(freq$freq >= 0.8) + 0.2, y = min(sz$tcga_auc), label = "core panel", hjust = 0, size = 2.4) +
  scale_x_continuous(breaks = sz$k) + coord_cartesian(ylim = c(0.99, 1.0015)) +
  labs(x = "Top-k genes by selection frequency", y = "TCGA AUC (ridge, ENA-trained)", title = "B  Panel size") + theme_ms()
save_fig(f6a + f6b + plot_layout(widths = c(1.1, 1)), "Figure6_genes_panel_size", 7.2, 3.7)

## ------------------------------------------------------ Figure 7: subgroups
sb <- rd("step11_tcga_subgroup_sensitivity_by_model.csv"); sb <- sb[sb$tier == "core", ]
ordr <- data.frame(variable = c("stage", "stage", "stage", "stage", "site", "site", "site", "histology", "histology", "msi", "msi"),
                   group = c("I", "II", "III", "IV", "Right colon", "Left colon", "Rectum", "Non-mucinous", "Mucinous", "MSS/pMMR", "MSI-H/dMMR"))
sb <- merge(sb, transform(ordr, ord = seq_len(nrow(ordr))), by = c("variable", "group"))
sb$label <- sprintf("%s: %s (n=%d)", ifelse(sb$variable == "msi", "MSI", tools::toTitleCase(sb$variable)), sb$group, sb$n)
sb$label <- factor(sb$label, levels = rev(unique(sb$label[order(sb$ord)])))
sb$model <- factor(MODEL_NAMES[sb$model], levels = MODEL_NAMES[c("ridge", "svm", "rf", "xgb", "knn")])
f7 <- ggplot(sb, aes(sensitivity, label, colour = model, shape = model)) +
  geom_point(size = 2, alpha = 0.9, position = position_jitter(width = 0, height = 0.12, seed = 1)) +
  scale_colour_manual(values = setNames(MODEL_COL[c("ridge", "svm", "rf", "xgb", "knn")], levels(sb$model))) +
  scale_x_continuous(limits = c(0.975, 1.003), breaks = seq(0.975, 1, 0.005)) +
  labs(x = "Tumor sensitivity at threshold 0.5 (TCGA, core panel)", y = NULL) + theme_ms() +
  theme(panel.grid.major.x = element_line(colour = "grey90"), legend.position = "bottom")
save_fig(f7, "Figure7_subgroups", 5.8, 4.2)

## --------------------- Figure S1: correlations of the core genes, per cohort
core_ids <- freq$ensembl_id[freq$freq >= 0.80]; names(core_ids) <- freq$symbol[freq$freq >= 0.80]
if (all(file.exists(need)) && exists("ena") && exists("tc")) {
  lc_ena <- logcpm_tmm(ena[cg, ]); lc_tca <- logcpm_tmm(tc[cg, ])
  mats <- list()
  for (co in levels(comp$cohort)[1:3]) mats[[co]] <- t(lc_ena[core_ids, em$sample[em$cohort == co]])
  mats[["TCGA"]] <- t(lc_tca[core_ids, ])
  gf <- file.path(DAT, "GSE292858_expr.csv")
  if (file.exists(gf)) { g <- fread(gf); gmat <- as.matrix(g[, -1]); rownames(gmat) <- g[[1]]; mats[["GSE292858"]] <- t(gmat[names(core_ids), ]) }
  mats <- lapply(mats, function(m) { colnames(m) <- names(core_ids)[match(colnames(m), core_ids, nomatch = NA)]; if (anyNA(colnames(m))) colnames(m) <- names(core_ids); m })
  dirn <- sign(rowMeans(lc_ena[core_ids, em$sample[em$condition == "Tumor"]]) - rowMeans(lc_ena[core_ids, em$sample[em$condition == "Normal"]]))
  gord <- names(core_ids)[order(dirn, names(core_ids))]
  panels <- lapply(names(mats), function(nm) {
    cm <- cor(mats[[nm]][, gord]); d <- as.data.frame(as.table(cm)); names(d) <- c("g1", "g2", "r")
    ggplot(d, aes(g1, g2, fill = r)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", r)), size = 1.9) +
      scale_fill_gradient2(low = "#b2182b", mid = "white", high = "#2166ac", limits = c(-1, 1), name = "r") +
      labs(x = NULL, y = NULL, title = nm) + theme_ms() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5),
        axis.text.y = element_text(size = 6.5), axis.line = element_blank(), axis.ticks = element_blank(), legend.title = element_text())
  })
  write.csv(do.call(rbind, lapply(names(mats), function(nm) { cm <- cor(mats[[nm]][, gord]); d <- as.data.frame(as.table(cm)); names(d) <- c("gene1", "gene2", "r"); d$cohort <- nm; d })),
            file.path(RES, "figureS1_core_gene_correlations.csv"), row.names = FALSE)
  save_fig(wrap_plots(panels, ncol = 3, guides = "collect"), "FigureS1_correlations", 7.2, 5.4)
} else message("Figure S1 skipped (needs data/ena_counts.csv and tcga_counts.csv).")

## ------- Optional supplementary figures from 03_reviewer_sensitivity_analyses.R
f <- file.path(RES, "step12_threshold_sensitivity.csv")
if (file.exists(f)) {
  th <- read.csv(f); th <- th[th$model %in% c("ridge", "score"), ]
  th$dataset_model <- paste(th$dataset, MODEL_NAMES[th$model], sep = ": ")
  nlab <- unique(th[, c("threshold", "n_genes")])
  s2 <- ggplot(th, aes(threshold, auc, colour = dataset_model)) + geom_line() + geom_point(size = 1.6) +
    geom_text(data = nlab, aes(threshold, min(th$auc) - 0.002, label = paste0(n_genes, " genes")), inherit.aes = FALSE, size = 2.3) +
    labs(x = "Selection-frequency threshold", y = "AUC", title = "Panel threshold sensitivity") + theme_ms() +
    theme(legend.position = "bottom")
  save_fig(s2, "FigureS2_threshold_sensitivity", 5.8, 3.6)
}
f <- file.path(RES, "step12_calibration_bins.csv")
if (file.exists(f)) {
  cb <- read.csv(f)
  s3 <- ggplot(cb, aes(pred, obs)) + geom_abline(linetype = "dashed", colour = "grey50") + geom_line(colour = COL[["core"]]) +
    geom_point(aes(size = n), colour = COL[["core"]]) + facet_grid(model ~ dataset) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Mean predicted tumor probability", y = "Observed tumor fraction", title = "External calibration (core panel)") +
    theme_ms() + theme(legend.position = "bottom")
  save_fig(s3, "FigureS3_calibration", 5.8, 4.2)
}
cat("\nAll figures written to the folder:", OUTF, "\n")
