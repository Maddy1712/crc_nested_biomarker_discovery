###############################################################################
# 03_reviewer_sensitivity_analyses.R
# Additional analyses requested in the reviewer action sheet (items R01, R03, R04, R05, R09, R10, R13, R14).
# Uses the panel saved by the full run (results/all_results.rds). Run AFTER:
#   00_prepare_data.R, 01_prepare_tcga_clinical.R, crc_revision_pipeline.R (QUICK <- FALSE)
# Switches in the block "USER SETTINGS" below. All outputs: results/step12_*.csv
# The first part (helpers + data loading + locked-validation functions) is copied unchanged from the main script.
###############################################################################
###############################################################################
# CRC tumour-vs-normal transcriptomic panel: REVISION PIPELINE
# R >= 4.3 (Windows / macOS / Linux). Run from the project folder.
#
# Steps (they match the revision guide):
#   0  Setup, packages, helper functions
#   1  Load and harmonise ENA (development) and TCGA (external) data
#   2  Technical checks (gene overlap, PCA across datasets, LINC00592-type problems)
#   3  Repeated nested CV + stability selection -> panel
#   4  Leakage demonstration: naive vs nested CV, and permuted labels
#   5  Baselines: best single gene, simple up/down score, published signatures
#   6  Leave-one-cohort-out (LOCO) validation
#   7  Locked external validation: TCGA + extra cohorts (GEO etc.)
#   8  Panel-size curve, tumour purity, clinical subgroups
#   9  Calibration and decision curve
#  10  Final DESeq2 on all ENA samples, save outputs
#
# Set QUICK <- FALSE first to test the whole script in a few minutes,
# then set QUICK <- FALSE for the real run.
###############################################################################

## ---------------------------------------------------------------- 0. SETUP
options(stringsAsFactors = FALSE)
QUICK <- FALSE
SEED  <- 2026
set.seed(SEED)

N_REPEATS <- if (QUICK) 2 else 10      # repeats of the 5-fold outer CV
N_PERM    <- if (QUICK) 2 else 10      # label permutations (leakage check)
STAB_THR  <- 0.60                      # selection-frequency threshold for panel
MODELS    <- if (QUICK) c("ridge", "svm") else c("ridge", "svm", "rf", "xgb", "knn")

# ---- input files (see guide, "Data you need") ----
F <- list(
  ena_counts  = "data/ena_counts.csv",           # genes x samples, raw counts
  ena_meta    = "data/ena_metadata.csv",         # sample, cohort, condition
  tcga_counts = "data/tcga_counts.csv",          # genes x samples, raw counts
  tcga_meta   = "data/tcga_metadata.csv",        # sample, condition (+ optional stage, msi, site, purity)
  gene_map    = "data/gene_map.csv",             # ensembl_id, symbol
  signatures  = "data/published_signatures.csv"  # optional: signature, gene, direction (+1/-1)
)
# ---- extra external cohorts. type: "log_expr" (already log2, e.g. microarray) or "counts"
#      id_type: "symbol" or "ensembl". Meta needs: sample, condition (Normal/Tumor)
EXT <- list(
  list(name = "GSE292858", expr = "data/GSE292858_expr.csv", meta = "data/GSE292858_meta.csv",
       type = "log_expr", id_type = "symbol")
  # list(name = "MY_RNASEQ", expr = "data/x_counts.csv", meta = "data/x_meta.csv",
  #      type = "counts", id_type = "ensembl")
)
OUT <- "results"; dir.create(OUT, showWarnings = FALSE)

need <- function(p, bioc = FALSE) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install(p, ask = FALSE, update = FALSE)
    } else install.packages(p)
  }
}
for (p in c("glmnet", "pROC", "e1071", "randomForest", "xgboost", "class")) need(p)
for (p in c("limma", "edgeR", "DESeq2")) need(p, TRUE)
suppressPackageStartupMessages({ library(glmnet); library(pROC); library(limma); library(edgeR) })

# ---------------------------------------------------------------- helpers
pdf_nc <- function(file, width = 7, height = 7) grDevices::pdf(file, width = width, height = height, compress = FALSE)
read_mat  <- function(f) { m <- as.matrix(read.csv(f, row.names = 1, check.names = FALSE)); storage.mode(m) <- "numeric"; m }
strip_ver <- function(x) sub("\\.[0-9]+$", "", x)
auc_rank  <- function(y, s) {                       # Mann-Whitney AUC, ties handled
  r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
class_w <- function(y) { w <- length(y) / (2 * table(y)); setNames(as.numeric(w), names(w)) }
cw      <- function(y) as.numeric(class_w(y)[as.character(y)])
make_folds <- function(strata, k) {                 # stratified fold ids
  strata <- as.character(strata); id <- integer(length(strata))
  for (s in unique(strata)) {
    idx <- sample(which(strata == s))
    id[idx] <- rep(sample(seq_len(k)), length.out = length(idx))
  }
  id
}
log_cpm <- function(counts) {                       # unsupervised TMM log2-CPM
  dge <- edgeR::calcNormFactors(edgeR::DGEList(counts), method = "TMM")
  edgeR::cpm(dge, log = TRUE, prior.count = 1)
}
fit_scaler   <- function(X) { sdv <- apply(X, 2, sd); sdv[sdv < 1e-8] <- 1; list(mu = colMeans(X), sd = sdv) }
apply_scaler <- function(X, sc) sweep(sweep(X, 2, sc$mu[colnames(X)], "-"), 2, sc$sd[colnames(X)], "/")
metrics <- function(y, p, thr = 0.5) {
  pred <- as.integer(p >= thr)
  sens <- sum(pred == 1 & y == 1) / sum(y == 1)
  spec <- sum(pred == 0 & y == 0) / sum(y == 0)
  c(auc = auc_rank(y, p), sens = sens, spec = spec, bal = (sens + spec) / 2)
}

# ---- differential expression inside a TRAINING set only (limma-voom, fast) ----
de_voom <- function(counts, y, cohort = NULL) {
  cp <- edgeR::cpm(counts)
  counts <- counts[rowSums(cp >= 1) >= min(table(y)), , drop = FALSE]
  dge <- edgeR::calcNormFactors(edgeR::DGEList(counts))
  grp <- factor(ifelse(y == 1, "Tumor", "Normal"), levels = c("Normal", "Tumor"))
  design <- model.matrix(~ grp)
  if (!is.null(cohort) && nlevels(droplevels(factor(cohort))) > 1) {
    d2 <- model.matrix(~ droplevels(factor(cohort)) + grp)
    if (qr(d2)$rank == ncol(d2)) design <- d2
  }
  v   <- limma::voom(dge, design)
  fit <- limma::eBayes(limma::lmFit(v, design))
  tt  <- limma::topTable(fit, coef = ncol(design), number = Inf, sort.by = "none")
  tt$gene <- rownames(tt); tt
}
top_degs <- function(tt, n = 500, lfc = 1, fdr = 0.05) {
  s <- tt[tt$adj.P.Val < fdr & abs(tt$logFC) > lfc, ]
  s <- s[order(s$adj.P.Val, -abs(s$logFC)), ]
  if (nrow(s) < 10) { s <- tt[order(tt$adj.P.Val, -abs(tt$logFC)), ]; n <- 100 }
  head(s$gene, n)
}
# ---- Elastic Net selection (alpha tuned by inner CV AUC; lambda.1se) ----
enet_select <- function(X, y, alphas = c(0.25, 0.5, 0.75), nfolds = 3, max_genes = 50) {
  fids <- make_folds(y, nfolds); w <- cw(y); best <- NULL
  for (a in alphas) {
    cv <- glmnet::cv.glmnet(X, y, family = "binomial", alpha = a, foldid = fids,
                            weights = w, type.measure = "auc", standardize = FALSE)
    sc <- max(cv$cvm)
    if (is.null(best) || sc > best$sc) best <- list(cv = cv, sc = sc)
  }
  get_sel <- function(s) { cf <- as.matrix(coef(best$cv, s = s))[-1, 1]; cf[cf != 0] }
  cf <- get_sel("lambda.1se")
  if (length(cf) < 5) cf <- get_sel("lambda.min")
  if (length(cf) < 5) {                              # last resort: smallest lambda with >= 5 genes
    lam <- best$cv$glmnet.fit$lambda; df <- best$cv$glmnet.fit$df
    i <- which(df >= 5)[1]; if (is.na(i)) i <- length(lam)
    cf <- get_sel(lam[i])
  }
  head(names(cf)[order(-abs(cf))], max_genes)
}
# ---- the full feature-selection step, run on TRAINING samples only ----
select_features <- function(counts, y, cohort, logc) {
  cand <- top_degs(de_voom(counts, y, cohort))
  X <- t(logc[cand, , drop = FALSE]); X <- apply_scaler(X, fit_scaler(X))
  enet_select(X, y)
}
# ---- classifiers ----
fit_predict <- function(model, Xtr, ytr, Xte) {
  wts <- class_w(ytr)
  switch(model,
    ridge = { f <- glmnet::cv.glmnet(Xtr, ytr, family = "binomial", alpha = 0, weights = cw(ytr), standardize = FALSE)
              as.numeric(predict(f, Xte, s = "lambda.min", type = "response")) },
    svm   = { m <- e1071::svm(Xtr, factor(ytr, levels = c(0, 1)), kernel = "radial", probability = TRUE, class.weights = wts)
              attr(predict(m, Xte, probability = TRUE), "probabilities")[, "1"] },
    rf    = { m <- randomForest::randomForest(Xtr, factor(ytr, levels = c(0, 1)), ntree = 500, classwt = wts)
              predict(m, Xte, type = "prob")[, "1"] },
    xgb   = { m <- xgboost::xgb.train(params = list(objective = "binary:logistic", max_depth = 3, eta = 0.05,
                                                    subsample = 0.8, colsample_bytree = 0.8,
                                                    scale_pos_weight = sum(ytr == 0) / sum(ytr == 1)),
                                      data = xgboost::xgb.DMatrix(Xtr, label = ytr), nrounds = 200, verbose = 0)
              predict(m, xgboost::xgb.DMatrix(Xte)) },
    knn   = { k <- min(11, max(3, 2 * floor(sqrt(nrow(Xtr)) / 2) + 1))
              kn <- class::knn(Xtr, Xte, factor(ytr), k = k, prob = TRUE)
              p <- attr(kn, "prob"); ifelse(as.character(kn) == "1", p, 1 - p) },
    stop("unknown model: ", model))
}
# ---- baselines trained on the training split: best single gene + simple up/down score ----
baseline_scores <- function(Xtr, ytr, Xte) {
  a   <- apply(Xtr, 2, auc_rank, y = ytr)
  dir <- ifelse(a >= 0.5, 1, -1)
  best <- names(which.max(abs(a - 0.5)))
  list(single = dir[best] * Xte[, best],
       score  = as.numeric(Xte %*% dir[colnames(Xte)]) / ncol(Xte),
       best   = best)
}
# ---- one train/test split: select genes (unless fixed), train all models, predict ----
run_split <- function(counts, logc, y, cohort, tr, te, models = MODELS, genes = NULL) {
  if (is.null(genes)) genes <- select_features(counts[, tr, drop = FALSE], y[tr], cohort[tr], logc[, tr, drop = FALSE])
  Xtr <- t(logc[genes, tr, drop = FALSE]); Xte <- t(logc[genes, te, drop = FALSE])
  sc  <- fit_scaler(Xtr); Xtr <- apply_scaler(Xtr, sc); Xte <- apply_scaler(Xte, sc)
  pr  <- do.call(cbind, lapply(models, function(m) fit_predict(m, Xtr, y[tr], Xte)))
  colnames(pr) <- models
  b <- baseline_scores(Xtr, y[tr], Xte)
  list(pred = cbind(pr, single = b$single, score = b$score), genes = genes)
}
# ---- k-fold CV. mode "nested": genes selected inside every training fold (honest).
#      mode "naive": genes supplied in advance from ALL samples (leaky; for comparison only) ----
cv_eval <- function(counts, logc, y, cohort, mode = "nested", models = MODELS, k = 5, fixed_genes = NULL) {
  fid  <- make_folds(paste(cohort, y), k)
  pred <- matrix(NA_real_, length(y), length(models) + 2, dimnames = list(NULL, c(models, "single", "score")))
  sel  <- vector("list", k)
  for (f in seq_len(k)) {
    tr <- which(fid != f); te <- which(fid == f)
    rs <- run_split(counts, logc, y, cohort, tr, te, models, genes = if (mode == "naive") fixed_genes else NULL)
    pred[te, ] <- rs$pred; sel[[f]] <- rs$genes
  }
  list(pred = pred, sel = sel, fold = fid)
}
perf_table <- function(y, P, models = MODELS) {
  do.call(rbind, lapply(colnames(P), function(m) {
    mt <- if (m %in% models) metrics(y, P[, m]) else c(auc = auc_rank(y, P[, m]), sens = NA, spec = NA, bal = NA)
    data.frame(model = m, t(mt))
  }))
}

## -------------------------------------------------- 1. LOAD AND HARMONISE
miss <- unlist(F[c("ena_counts", "ena_meta", "tcga_counts", "tcga_meta")]); miss <- miss[!file.exists(miss)]
if (length(miss)) stop("Input file(s) not found. Working directory is: ", getwd(), "\nMissing:\n  ",
                       paste(miss, collapse = "\n  "),
                       "\nRun 00_prepare_data.R first, and use setwd() to point R at your project folder.", call. = FALSE)
ena_raw <- read_mat(F$ena_counts); ena_counts <- rowsum(ena_raw, strip_ver(rownames(ena_raw))); rm(ena_raw)
ena_meta   <- read.csv(F$ena_meta)
stopifnot(all(c("sample", "cohort", "condition") %in% names(ena_meta)))
ena_meta   <- ena_meta[match(colnames(ena_counts), ena_meta$sample), ]
stopifnot(!anyNA(ena_meta$sample), all(ena_meta$condition %in% c("Normal", "Tumor")))
y_ena <- as.integer(ena_meta$condition == "Tumor"); cohort_ena <- ena_meta$cohort

tcga_raw <- read_mat(F$tcga_counts); tcga_counts <- rowsum(tcga_raw, strip_ver(rownames(tcga_raw))); rm(tcga_raw)
tcga_meta   <- read.csv(F$tcga_meta)
# the metadata may list fewer samples than the count file (e.g. one primary tumour per patient): use only those
tcga_counts <- tcga_counts[, intersect(colnames(tcga_counts), tcga_meta$sample), drop = FALSE]
tcga_meta   <- tcga_meta[match(colnames(tcga_counts), tcga_meta$sample), ]
stopifnot(!anyNA(tcga_meta$sample), all(tcga_meta$condition %in% c("Normal", "Tumor")))
y_tca <- as.integer(tcga_meta$condition == "Tumor")

if (file.exists(F$gene_map)) {
  gmap <- read.csv(F$gene_map); sym <- setNames(gmap$symbol, gmap$ensembl_id)
} else sym <- setNames(rownames(ena_counts), rownames(ena_counts))
to_sym <- function(ids) { s <- sym[ids]; s[is.na(s)] <- ids[is.na(s)]; unname(s) }

common <- intersect(rownames(ena_counts), rownames(tcga_counts))
# Counting artefacts removed BEFORE any modelling (label-free decision, documented in the guide):
# LINC00592 correlates r ~ 1.0 with KRT80 in all three ENA cohorts but has ~0 counts in TCGA,
# which indicates reads from its overlapping neighbour KRT80 were assigned to it (strand/annotation artefact).
DROP_SYMBOLS <- c("LINC00592")
drop_ids <- names(sym)[sym %in% DROP_SYMBOLS]
common <- setdiff(common, drop_ids)
cat("Genes: ENA", nrow(ena_counts), "| TCGA", nrow(tcga_counts), "| shared", length(common), "\n")
ena_counts  <- ena_counts[common, ]; tcga_counts <- tcga_counts[common, ]
logc_ena <- log_cpm(ena_counts); logc_tca <- log_cpm(tcga_counts)
print(table(cohort_ena, ena_meta$condition)); print(table(tcga_meta$condition))
# Screen for other genes clearly expressed in ENA but absent in TCGA (possible annotation / strand / multi-mapping artefacts).
# Uses the higher of the normal and tumour group means, so genes that are only high in normals are not flagged by mistake.
grp_max <- function(lc, y) pmax(rowMeans(lc[, y == 0, drop = FALSE]), rowMeans(lc[, y == 1, drop = FALSE]))
disc <- data.frame(ensembl_id = rownames(logc_ena), symbol = to_sym(rownames(logc_ena)),
                   ena_max = grp_max(logc_ena, y_ena), tcga_max = grp_max(logc_tca, y_tca))
disc <- disc[disc$ena_max >= 3 & disc$tcga_max <= 0.5, ]
write.csv(disc, file.path(OUT, "step2_expressed_in_ENA_absent_in_TCGA.csv"), row.names = FALSE)
cat("Genes expressed in ENA but absent in TCGA:", nrow(disc), "(see step2 csv)\n")



## ---- functions from the locked external validation step (copied unchanged)
## ------------------------------ 7. LOCKED EXTERNAL VALIDATION
# Models are trained on ALL ENA samples using only the panel genes. External data are never used for fitting.
# scale_mode "train": ENA mean/SD (suitable for RNA-seq from a similar pipeline)
# scale_mode "cohort": z-score each gene inside the external cohort (needed across platforms, e.g. microarray)
locked_predict <- function(genes, Xext, scale_mode = "train", models = MODELS) {
  genes <- intersect(genes, colnames(Xext))
  Xtr <- t(logc_ena[genes, , drop = FALSE]); sc <- fit_scaler(Xtr); Xtr <- apply_scaler(Xtr, sc)
  Xe  <- Xext[, genes, drop = FALSE]
  Xe  <- if (scale_mode == "train") apply_scaler(Xe, sc) else apply_scaler(Xe, fit_scaler(Xe))
  set.seed(SEED)
  pr <- do.call(cbind, lapply(models, function(m) fit_predict(m, Xtr, y_ena, Xe))); colnames(pr) <- models
  b  <- baseline_scores(Xtr, y_ena, Xe)
  cbind(pr, single = b$single, score = b$score)
}
evaluate_external <- function(name, Xext, yext, genes) {
  res <- list(); n0 <- sum(yext == 0); n1 <- sum(yext == 1)
  for (sm in c("train", "cohort")) {
    P  <- locked_predict(genes, Xext, sm)
    pt <- perf_table(yext, P)
    ci <- sapply(colnames(P), function(m) as.numeric(pROC::ci.auc(
            pROC::roc(yext, P[, m], levels = c(0, 1), direction = "<", quiet = TRUE), method = "delong")))
    pt$auc_lo <- ci[1, ]; pt$auc_hi <- ci[3, ]
    bt <- function(x, n) if (is.na(x)) c(NA, NA) else binom.test(round(x * n), n)$conf.int
    pt$spec_lo <- sapply(pt$spec, function(x) bt(x, n0)[1]); pt$spec_hi <- sapply(pt$spec, function(x) bt(x, n0)[2])
    pt$sens_lo <- sapply(pt$sens, function(x) bt(x, n1)[1]); pt$sens_hi <- sapply(pt$sens, function(x) bt(x, n1)[2])
    pt$scale <- sm; pt$dataset <- name; pt$n_normal <- n0; pt$n_tumour <- n1; pt$genes_used <- length(intersect(genes, colnames(Xext)))
    res[[sm]] <- list(tab = pt, P = P)
  }
  res
}
gene_tab <- function(lc, y, genes, tag) {      # lc = genes x samples
  g <- intersect(genes, rownames(lc))
  a <- sapply(g, function(i) auc_rank(y, lc[i, ]))
  data.frame(ensembl_id = g, symbol = to_sym(g), delta_log2 = sapply(g, function(i) mean(lc[i, y == 1]) - mean(lc[i, y == 0])),
             auc = pmax(a, 1 - a), dataset = tag, row.names = NULL)
}


load_ext <- function(e) {
  m <- read_mat(e$expr); meta <- read.csv(e$meta)
  stopifnot(all(c("sample", "condition") %in% names(meta)))
  meta <- meta[meta$condition %in% c("Normal", "Tumor") & meta$sample %in% colnames(m), ]   # drop e.g. adenoma
  m <- m[, meta$sample, drop = FALSE]
  if (e$id_type == "symbol") {
    umap <- sym[!is.na(sym) & sym != "" & !(sym %in% sym[duplicated(sym)])]   # unambiguous symbols only
    ids <- names(umap)[match(rownames(m), umap)]
  } else ids <- strip_ver(rownames(m))
  ok <- !is.na(ids); m <- m[ok, , drop = FALSE]; ids <- ids[ok]
  agg <- rowsum(m, ids)
  lc <- if (e$type == "counts") log_cpm(agg) else agg / as.numeric(table(factor(ids, levels = rownames(agg))))
  list(X = t(lc), y = as.integer(meta$condition == "Tumor"), name = e$name)
}



## =============================================================== USER SETTINGS
N_BOOT   <- 2000          # cluster-bootstrap replicates (patients are resampled)
RUN_R01  <- FALSE         # TRUE = fully nested inner tuning check (slow: roughly 30-90 minutes)
R01_REPEATS <- 2          # repeats of 5-fold outer CV for the R01 check
GTF_FILE <- "annotation.gtf"   # optional: path to the GTF used for quantification (for R10 coordinates)

## =============================================================== PREPARATION
saved   <- readRDS(file.path(OUT, "all_results.rds")); freq_df <- saved$freq
core    <- freq_df$ensembl_id[freq_df$freq >= 0.80]
X_tca   <- t(logc_tca)
gse <- NULL
for (e in EXT) if (file.exists(e$expr) && file.exists(e$meta)) gse <- load_ext(e)
if (is.null(gse)) stop("GSE292858 files not found in data/.")
gse_patient  <- sub("^((CV|CRC)[0-9]+).*", "\\1", rownames(gse$X))
tcga_patient <- if ("patient" %in% names(tcga_meta)) tcga_meta$patient else tcga_meta$sample
auc_na <- c(auc = NA_real_, sens = NA_real_, spec = NA_real_, bal = NA_real_, mcc = NA_real_)
conf_metrics <- function(y, p, thr = 0.5) {
  pred <- as.integer(p >= thr)
  tp <- sum(pred == 1 & y == 1); fn <- sum(pred == 0 & y == 1); tn <- sum(pred == 0 & y == 0); fp <- sum(pred == 1 & y == 0)
  sens <- tp / (tp + fn); spec <- tn / (tn + fp); den <- sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  c(auc = auc_rank(y, p), sens = sens, spec = spec, bal = (sens + spec) / 2, mcc = if (den > 0) (tp * tn - fp * fn) / den else NA_real_)
}
metric_vec <- function(y, p, m) if (m %in% MODELS) conf_metrics(y, p) else { v <- auc_na; v["auc"] <- auc_rank(y, p); v }

## ------------------------------------------------ R04: patient accounting
acc <- rbind(
  data.frame(dataset = "TCGA", samples = length(y_tca), patients = length(unique(tcga_patient)), normal = sum(y_tca == 0), tumor = sum(y_tca == 1),
             patients_with_normal_and_tumor = length(intersect(tcga_patient[y_tca == 0], tcga_patient[y_tca == 1])),
             patients_with_more_than_one_tumor = sum(table(tcga_patient[y_tca == 1]) > 1)),
  data.frame(dataset = "GSE292858", samples = length(gse$y), patients = length(unique(gse_patient)), normal = sum(gse$y == 0), tumor = sum(gse$y == 1),
             patients_with_normal_and_tumor = length(intersect(gse_patient[gse$y == 0], gse_patient[gse$y == 1])),
             patients_with_more_than_one_tumor = sum(table(gse_patient[gse$y == 1]) > 1)))
write.csv(acc, file.path(OUT, "step12_patient_accounting.csv"), row.names = FALSE); print(acc)

## ------------------------------------------------ R04 + R07 + R13: patient-level cluster bootstrap
cluster_boot <- function(y, P, patient, B = N_BOOT) {
  idx_by <- split(seq_along(patient), patient); pid <- names(idx_by); mods <- colnames(P)
  est <- sapply(mods, function(m) metric_vec(y, P[, m], m))
  arr <- array(NA_real_, dim = c(5, length(mods), B), dimnames = list(rownames(est), mods, NULL))
  for (b in seq_len(B)) {
    ii <- unlist(idx_by[sample(pid, length(pid), replace = TRUE)], use.names = FALSE); yb <- y[ii]
    if (length(unique(yb)) < 2) next
    arr[, , b] <- sapply(mods, function(m) metric_vec(yb, P[ii, m], m))
  }
  lo <- apply(arr, c(1, 2), quantile, probs = 0.025, na.rm = TRUE); hi <- apply(arr, c(1, 2), quantile, probs = 0.975, na.rm = TRUE)
  do.call(rbind, lapply(mods, function(m) data.frame(model = m, metric = rownames(est), estimate = est[, m], lo = lo[, m], hi = hi[, m])))
}
set.seed(SEED); boot_out <- list()
P_tca <- locked_predict(core, X_tca, "train"); P_gse <- locked_predict(core, gse$X, "cohort"); P_gse_tr <- locked_predict(core, gse$X, "train")
b1 <- cluster_boot(y_tca, P_tca, tcga_patient);  b1$dataset <- "TCGA"; b1$scale <- "ENA parameters"
b2 <- cluster_boot(gse$y, P_gse, gse_patient);   b2$dataset <- "GSE292858"; b2$scale <- "within-cohort"
b3 <- cluster_boot(gse$y, P_gse_tr, gse_patient); b3$dataset <- "GSE292858"; b3$scale <- "ENA parameters"
boot_all <- rbind(b1, b2, b3); rownames(boot_all) <- NULL
write.csv(boot_all, file.path(OUT, "step12_external_metrics_cluster_bootstrap.csv"), row.names = FALSE)
print(subset(boot_all, dataset == "TCGA" & metric %in% c("auc", "sens", "spec"), select = c(model, metric, estimate, lo, hi)))

## GSE292858: one tumor region per patient (first region) + the patient's normal sample
first_t <- tapply(which(gse$y == 1), gse_patient[gse$y == 1], function(i) i[1])
keep1 <- sort(c(unlist(first_t), which(gse$y == 0)))
one <- do.call(rbind, lapply(colnames(P_gse), function(m) data.frame(model = m, t(metric_vec(gse$y[keep1], P_gse[keep1, m], m)))))
one$n_samples <- length(keep1); write.csv(one, file.path(OUT, "step12_GSE292858_one_tumor_per_patient.csv"), row.names = FALSE); print(one)

## paired TCGA patients only (normal + tumor from the same patient)
pairs <- intersect(tcga_patient[y_tca == 0], tcga_patient[y_tca == 1]); ip <- which(tcga_patient %in% pairs)
pr <- do.call(rbind, lapply(colnames(P_tca), function(m) data.frame(model = m, t(metric_vec(y_tca[ip], P_tca[ip, m], m)))))
pr$n_patients <- length(pairs); write.csv(pr, file.path(OUT, "step12_TCGA_paired_patients_only.csv"), row.names = FALSE)

## ------------------------------------------------ R05: threshold sensitivity
th_rows <- list()
for (t in c(0.60, 0.70, 0.75, 0.80, 0.85, 0.90)) {
  g <- freq_df$ensembl_id[freq_df$freq >= t]; if (length(g) < 2) next
  for (ds in c("TCGA", "GSE292858")) {
    P <- if (ds == "TCGA") locked_predict(g, X_tca, "train") else locked_predict(g, gse$X, "cohort")
    y <- if (ds == "TCGA") y_tca else gse$y
    th_rows[[length(th_rows) + 1]] <- do.call(rbind, lapply(colnames(P), function(m)
      data.frame(threshold = t, n_genes = length(g), genes = paste(to_sym(g), collapse = ","), dataset = ds, model = m, t(metric_vec(y, P[, m], m)))))
  }
}
th_tab <- do.call(rbind, th_rows); write.csv(th_tab, file.path(OUT, "step12_threshold_sensitivity.csv"), row.names = FALSE)
print(unique(th_tab[, c("threshold", "n_genes", "genes")]))

## ------------------------------------------------ R03: single-sample-compatible normalization (no TMM, no cohort information)
lib_logcpm <- function(m) log2(sweep(m, 2, colSums(m), "/") * 1e6 + 1)
logc_ena_tmm <- logc_ena
logc_ena <- lib_logcpm(ena_counts)                                  # training data: per-sample library-size normalization only
P_ss <- locked_predict(core, t(lib_logcpm(tcga_counts)), "train")
logc_ena <- logc_ena_tmm
ss <- do.call(rbind, lapply(colnames(P_ss), function(m) data.frame(model = m, t(metric_vec(y_tca, P_ss[, m], m)))))
ss$normalization <- "log2(CPM+1), per-sample library size only"
write.csv(ss, file.path(OUT, "step12_TCGA_single_sample_normalization.csv"), row.names = FALSE); print(ss)

## ------------------------------------------------ R14: external calibration
cal_rows <- list(); bin_rows <- list()
for (ds in c("TCGA", "GSE292858")) {
  P <- if (ds == "TCGA") P_tca else P_gse; y <- if (ds == "TCGA") y_tca else gse$y
  for (m in c("ridge", "svm")) {
    p <- pmin(pmax(P[, m], 1e-4), 1 - 1e-4)
    fit <- tryCatch(suppressWarnings(glm(y ~ qlogis(p), family = binomial)), error = function(e) NULL)
    cal_rows[[length(cal_rows) + 1]] <- data.frame(dataset = ds, model = m, brier = mean((p - y)^2),
      cal_intercept = if (is.null(fit)) NA else unname(coef(fit)[1]), cal_slope = if (is.null(fit)) NA else unname(coef(fit)[2]))
    br <- unique(quantile(p, seq(0, 1, 0.2))); if (length(br) < 3) br <- c(0, 0.5, 1)
    bin <- cut(p, br, include.lowest = TRUE)
    bin_rows[[length(bin_rows) + 1]] <- data.frame(dataset = ds, model = m, pred = as.numeric(tapply(p, bin, mean)), obs = as.numeric(tapply(y, bin, mean)), n = as.integer(table(bin)))
  }
}
write.csv(do.call(rbind, cal_rows), file.path(OUT, "step12_external_calibration.csv"), row.names = FALSE)
write.csv(do.call(rbind, bin_rows), file.path(OUT, "step12_calibration_bins.csv"), row.names = FALSE)
print(do.call(rbind, cal_rows))

## ------------------------------------------------ R09: correlations among the core genes, per cohort
dirn <- sign(rowMeans(logc_ena[core, y_ena == 1]) - rowMeans(logc_ena[core, y_ena == 0]))
mats <- list(); for (co in unique(cohort_ena)) mats[[co]] <- t(logc_ena[core, cohort_ena == co])
mats[["TCGA"]] <- t(logc_tca[core, ]); cg <- intersect(core, colnames(gse$X)); mats[["GSE292858"]] <- gse$X[, cg, drop = FALSE]
cor_long <- list(); cor_rng <- list()
for (nm in names(mats)) {
  m <- mats[[nm]]; cm <- cor(m); gs <- colnames(m); dd <- dirn[gs]
  cor_long[[nm]] <- data.frame(cohort = nm, gene1 = to_sym(rep(gs, each = length(gs))), gene2 = to_sym(rep(gs, times = length(gs))), r = as.numeric(cm))
  pick <- function(a, b) { v <- c(); for (i in a) for (j in b) if (i != j) v <- c(v, cm[i, j]); v }
  dn <- gs[dd < 0]; up <- gs[dd > 0]; r1 <- pick(dn, dn); r2 <- pick(up, up); r3 <- pick(dn, up)
  cor_rng[[nm]] <- data.frame(cohort = nm, n_genes = length(gs), down_down_min = min(r1), down_down_max = max(r1), up_up_min = min(r2), up_up_max = max(r2),
                              cross_min = min(r3), cross_max = max(r3), pc1_variance = { s <- svd(scale(m), nu = 0, nv = 0)$d; s[1]^2 / sum(s^2) })
}
write.csv(do.call(rbind, cor_long), file.path(OUT, "step12_core_gene_correlations.csv"), row.names = FALSE)
cor_rng <- do.call(rbind, cor_rng); write.csv(cor_rng, file.path(OUT, "step12_core_correlation_ranges.csv"), row.names = FALSE); print(round(cor_rng[, -1], 2))

## ------------------------------------------------ R10: LINC00592 / KRT80 evidence
ena_all  <- read_mat(F$ena_counts);  ena_all  <- rowsum(ena_all,  strip_ver(rownames(ena_all)))
tcga_all <- read_mat(F$tcga_counts); tcga_all <- rowsum(tcga_all, strip_ver(rownames(tcga_all))); tcga_all <- tcga_all[, intersect(colnames(tcga_all), tcga_meta$sample)]
id_l <- names(sym)[which(sym == "LINC00592")][1]; id_k <- names(sym)[which(sym == "KRT80")][1]
ev <- list()
if (!is.na(id_l) && id_l %in% rownames(ena_all)) {
  lcpm <- function(m) log2(sweep(m, 2, colSums(m), "/") * 1e6 + 1)
  for (co in unique(cohort_ena)) { s <- which(cohort_ena == co); lc <- lcpm(ena_all[, s])
    ev[[co]] <- data.frame(cohort = co, pearson_log2cpm = cor(lc[id_l, ], lc[id_k, ]), spearman_log2cpm = cor(lc[id_l, ], lc[id_k, ], method = "spearman"),
      median_count_LINC00592_normal = median(ena_all[id_l, s][y_ena[s] == 0]), median_count_LINC00592_tumor = median(ena_all[id_l, s][y_ena[s] == 1]),
      median_count_KRT80_normal = median(ena_all[id_k, s][y_ena[s] == 0]), median_count_KRT80_tumor = median(ena_all[id_k, s][y_ena[s] == 1])) }
  if (id_l %in% rownames(tcga_all)) { lc <- lcpm(tcga_all)
    ev[["TCGA"]] <- data.frame(cohort = "TCGA", pearson_log2cpm = cor(lc[id_l, ], lc[id_k, ]), spearman_log2cpm = cor(lc[id_l, ], lc[id_k, ], method = "spearman"),
      median_count_LINC00592_normal = median(tcga_all[id_l, y_tca == 0]), median_count_LINC00592_tumor = median(tcga_all[id_l, y_tca == 1]),
      median_count_KRT80_normal = median(tcga_all[id_k, y_tca == 0]), median_count_KRT80_tumor = median(tcga_all[id_k, y_tca == 1])) }
  evd <- do.call(rbind, ev); write.csv(evd, file.path(OUT, "step12_LINC00592_KRT80_evidence.csv"), row.names = FALSE); print(evd)
}
if (file.exists(GTF_FILE)) {                                           # genomic coordinates, strand and overlap
  g <- tryCatch(fread(GTF_FILE, sep = "\t", header = FALSE, quote = "", fill = TRUE, select = 1:9), error = function(e) NULL)
  if (!is.null(g)) { g <- g[V3 == "gene"]; g[, gene_name := sub('.*gene_name "([^"]+)".*', "\\1", V9)]; g[, gene_id := sub('.*gene_id "([^"]+)".*', "\\1", V9)]
    gg <- g[gene_name %in% c("LINC00592", "KRT80"), .(gene_name, gene_id, chr = V1, start = V4, end = V5, strand = V7)]
    if (nrow(gg) == 2) gg[, overlap_bp := max(0, min(end) - max(start) + 1)]
    write.csv(gg, file.path(OUT, "step12_LINC00592_KRT80_coordinates.csv"), row.names = FALSE); print(gg) }
} else message("GTF_FILE not found: genomic coordinates for LINC00592 and KRT80 were not extracted (set GTF_FILE).")

## ------------------------------------------------ R01 (optional): fully nested inner tuning of alpha
if (RUN_R01) {
  select_features_inner <- function(counts, y, cohort, logc, alphas = c(0.25, 0.5, 0.75)) {
    fids <- make_folds(y, 3)
    inner_auc <- sapply(alphas, function(a) mean(sapply(1:3, function(f) {
      tr <- which(fids != f); va <- which(fids == f)
      tryCatch({
        cand <- top_degs(de_voom(counts[, tr, drop = FALSE], y[tr], cohort[tr]))             # DE inside the inner-training fold
        Xtr <- t(logc[cand, tr, drop = FALSE]); sc <- fit_scaler(Xtr); Xtr <- apply_scaler(Xtr, sc)
        Xva <- apply_scaler(t(logc[cand, va, drop = FALSE]), sc)
        cv <- glmnet::cv.glmnet(Xtr, y[tr], family = "binomial", alpha = a, weights = cw(y[tr]), type.measure = "auc", standardize = FALSE, nfolds = 3)
        auc_rank(y[va], as.numeric(predict(cv, Xva, s = "lambda.1se", type = "response")))
      }, error = function(e) NA_real_) }), na.rm = TRUE))
    a_best <- alphas[which.max(inner_auc)]
    cand <- top_degs(de_voom(counts, y, cohort)); X <- t(logc[cand, , drop = FALSE]); X <- apply_scaler(X, fit_scaler(X))
    enet_select(X, y, alphas = a_best)
  }
  r1_pred <- list(); r1_sel <- list()
  for (r in seq_len(R01_REPEATS)) {
    set.seed(SEED + 100 + r); fid <- make_folds(paste(cohort_ena, y_ena), 5)
    pred <- matrix(NA_real_, length(y_ena), 2, dimnames = list(NULL, c("ridge", "svm")))
    for (f in 1:5) {
      tr <- which(fid != f); te <- which(fid == f)
      genes <- select_features_inner(ena_counts[, tr, drop = FALSE], y_ena[tr], cohort_ena[tr], logc_ena[, tr, drop = FALSE])
      rs <- run_split(ena_counts, logc_ena, y_ena, cohort_ena, tr, te, models = c("ridge", "svm"), genes = genes)
      pred[te, ] <- rs$pred[, c("ridge", "svm")]; r1_sel[[length(r1_sel) + 1]] <- genes
    }
    r1_pred[[r]] <- apply(pred, 2, auc_rank, y = y_ena); cat("R01 repeat", r, "done\n")
  }
  sel_f <- sort(table(unlist(r1_sel)) / length(r1_sel), decreasing = TRUE)
  r1 <- data.frame(model = c("ridge", "svm"), inner_nested_auc = rowMeans(do.call(cbind, r1_pred)),
                   main_run_auc = saved$nested_auc[, c("ridge", "svm")] |> colMeans())
  write.csv(r1, file.path(OUT, "step12_R01_inner_nested_check_auc.csv"), row.names = FALSE)
  rf <- data.frame(ensembl_id = names(sel_f), symbol = to_sym(names(sel_f)), freq_inner_nested = as.numeric(sel_f))
  rf$freq_main_run <- freq_df$freq[match(rf$ensembl_id, freq_df$ensembl_id)]
  write.csv(rf, file.path(OUT, "step12_R01_inner_nested_check_frequencies.csv"), row.names = FALSE)
  print(r1); print(head(rf, 15))
}
cat("\nDONE. Results: step12_*.csv in", OUT, "\n")
