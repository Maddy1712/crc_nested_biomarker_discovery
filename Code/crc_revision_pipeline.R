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
# Set QUICK <- TRUE first to test the whole script in a few minutes,
# then set QUICK <- FALSE for the real run.
###############################################################################

## ---------------------------------------------------------------- 0. SETUP
options(stringsAsFactors = FALSE)
QUICK <- TRUE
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

## ------------------------------------------------ 2. TECHNICAL CHECKS
# (a) Strandedness must be checked per ENA cohort outside R (RSeQC infer_experiment.py; see guide).
# (b) Look at a problem gene in both datasets: raw counts and mean logCPM (e.g. LINC00592)
gene_check <- function(symbol) {
  id <- names(sym)[which(sym == symbol)][1]
  if (is.na(id) || !id %in% rownames(logc_ena)) { cat(symbol, ": not found in shared genes\n"); return(invisible()) }
  f <- function(lc, y) c(normal = mean(lc[id, y == 0]), tumour = mean(lc[id, y == 1]))
  print(rbind(ENA = f(logc_ena, y_ena), TCGA = f(logc_tca, y_tca)))
  cat("median raw count ENA / TCGA:", median(ena_counts[id, ]), "/", median(tcga_counts[id, ]), "\n")
}
gene_check("LINC00592")
# (c) PCA of both datasets together: does the dataset (platform) dominate?
comb <- cbind(logc_ena, logc_tca)
vg   <- order(apply(comb, 1, var), decreasing = TRUE)[1:1000]
pc   <- prcomp(t(comb[vg, ]), scale. = TRUE)
grp  <- factor(c(paste0("ENA-", cohort_ena), rep("TCGA", ncol(logc_tca))))
pdf_nc(file.path(OUT, "step2_pca_ena_tcga.pdf"), 7, 6)
plot(pc$x[, 1], pc$x[, 2], col = as.integer(grp), pch = ifelse(c(y_ena, y_tca) == 1, 16, 1), xlab = "PC1", ylab = "PC2",
     main = "ENA + TCGA (filled = tumour, open = normal)")
legend("topright", legend = levels(grp), col = seq_along(levels(grp)), pch = 16, cex = 0.7)
dev.off()

## ---------------------------- 3. REPEATED NESTED CV + STABILITY SELECTION
rep_res <- vector("list", N_REPEATS); sel_all <- list()
for (r in seq_len(N_REPEATS)) {
  set.seed(SEED + r)
  rep_res[[r]] <- cv_eval(ena_counts, logc_ena, y_ena, cohort_ena, mode = "nested")
  sel_all <- c(sel_all, rep_res[[r]]$sel)
  cat("nested CV repeat", r, "of", N_REPEATS, "done\n")
}
sel_freq <- sort(table(unlist(sel_all)) / length(sel_all), decreasing = TRUE)
freq_df  <- data.frame(ensembl_id = names(sel_freq), symbol = to_sym(names(sel_freq)), freq = as.numeric(sel_freq))
write.csv(freq_df, file.path(OUT, "step3_selection_frequency.csv"), row.names = FALSE)
panel <- names(sel_freq)[sel_freq >= STAB_THR]
if (length(panel) < 3) { warning("fewer than 3 stable genes; using top 9"); panel <- head(names(sel_freq), 9) }
cat("Stable panel (", length(panel), "genes ):", paste(to_sym(panel), collapse = ", "), "\n")
cat("Genes selected at least once:", length(sel_freq), "| only in <10% of fits:", sum(sel_freq < 0.1), "\n")

# Honest (nested) performance: pooled out-of-fold AUC per repeat
nested_auc <- t(sapply(rep_res, function(x) apply(x$pred, 2, auc_rank, y = y_ena)))
nested_sum <- data.frame(model = colnames(nested_auc), mean = colMeans(nested_auc), sd = apply(nested_auc, 2, sd))
write.csv(nested_sum, file.path(OUT, "step3_nested_cv_auc.csv"), row.names = FALSE)
print(nested_sum)
best_model <- names(which.max(colMeans(nested_auc)[MODELS]))

# Collinearity: cluster panel genes (|r| >= 0.9 in ENA) and keep one per cluster
if (length(panel) > 2) {
  cl <- cutree(hclust(as.dist(1 - abs(cor(t(logc_ena[panel, ])))), "average"), h = 0.1)
  panel_reduced <- sapply(split(panel, cl), function(g) g[which.max(sel_freq[g])])
  cat("Reduced (de-correlated) panel:", paste(to_sym(panel_reduced), collapse = ", "), "\n")
} else panel_reduced <- panel

## ------------------------------------- 4. LEAKAGE DEMONSTRATION
set.seed(SEED)
genes_all <- select_features(ena_counts, y_ena, cohort_ena, logc_ena)   # uses ALL samples = leak
naive <- cv_eval(ena_counts, logc_ena, y_ena, cohort_ena, mode = "naive", fixed_genes = genes_all)
leak_tab <- rbind(naive_CV = apply(naive$pred, 2, auc_rank, y = y_ena), nested_CV = colMeans(nested_auc))
write.csv(leak_tab, file.path(OUT, "step4_naive_vs_nested_auc.csv"))
print(round(leak_tab, 3))

perm_check <- function(n_perm) {              # labels shuffled WITHIN each cohort: true AUC should be ~0.5
  do.call(rbind, lapply(seq_len(n_perm), function(i) {
    yp <- y_ena
    for (co in unique(cohort_ena)) { idx <- which(cohort_ena == co); yp[idx] <- sample(y_ena[idx]) }
    ne <- cv_eval(ena_counts, logc_ena, yp, cohort_ena, "nested", models = "ridge")
    g  <- select_features(ena_counts, yp, cohort_ena, logc_ena)
    na <- cv_eval(ena_counts, logc_ena, yp, cohort_ena, "naive", models = "ridge", fixed_genes = g)
    data.frame(perm = i, nested = auc_rank(yp, ne$pred[, "ridge"]), naive = auc_rank(yp, na$pred[, "ridge"]))
  }))
}
perm <- perm_check(N_PERM)
write.csv(perm, file.path(OUT, "step4_permutation_check.csv"), row.names = FALSE)
cat("Permuted labels, mean AUC: nested =", round(mean(perm$nested), 3), "| naive =", round(mean(perm$naive), 3), "\n")

## ------------------------------------------------------ 5. BASELINES
# Out-of-fold (repeat 1) comparison: best model vs simple score and best single gene
p1 <- rep_res[[1]]$pred
roc_of <- function(s) pROC::roc(y_ena, s, levels = c(0, 1), direction = "<", quiet = TRUE)
base_cmp <- do.call(rbind, lapply(c("score", "single"), function(b) {
  t <- tryCatch(pROC::roc.test(roc_of(p1[, best_model]), roc_of(p1[, b]), method = "delong"), error = function(e) NULL)
  data.frame(model = best_model, baseline = b, auc_model = auc_rank(y_ena, p1[, best_model]),
             auc_baseline = auc_rank(y_ena, p1[, b]), delong_p = if (is.null(t)) NA else t$p.value)
}))
write.csv(base_cmp, file.path(OUT, "step5_baseline_vs_model.csv"), row.names = FALSE)
print(base_cmp)

# Published signatures (optional): file with columns signature, gene (symbol), direction (+1/-1)
sig_auc <- function(Xs, y, dataset) {          # Xs = samples x genes (shared ID space), z-scored within dataset
  if (!file.exists(F$signatures)) return(NULL)
  sg <- read.csv(F$signatures); out <- list()
  for (s in unique(sg$signature)) {
    d <- sg[sg$signature == s, ]; ids <- names(sym)[match(d$gene, sym)]
    ok <- !is.na(ids) & ids %in% colnames(Xs)
    if (sum(ok) < 2) next
    Z <- scale(Xs[, ids[ok], drop = FALSE])
    sc <- as.numeric(Z %*% d$direction[ok]) / sum(ok)
    out[[s]] <- data.frame(dataset = dataset, signature = s, genes_found = sum(ok), genes_total = nrow(d), auc = auc_rank(y, sc))
  }
  do.call(rbind, out)
}

## -------------------------------------------- 6. LEAVE-ONE-COHORT-OUT
loco <- list()
for (co in unique(cohort_ena)) {
  te <- which(cohort_ena == co); tr <- which(cohort_ena != co)
  rs <- run_split(ena_counts, logc_ena, y_ena, cohort_ena, tr, te)
  pt <- perf_table(y_ena[te], rs$pred); pt$held_out <- co; pt$n_normal <- sum(y_ena[te] == 0); pt$n_tumour <- sum(y_ena[te] == 1)
  loco[[co]] <- pt
  cat("LOCO", co, "done\n")
}
loco_tab <- do.call(rbind, loco)
write.csv(loco_tab, file.path(OUT, "step6_loco.csv"), row.names = FALSE)
print(loco_tab)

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

ext_tab <- list(); gene_tabs <- list(gene_tab(logc_ena, y_ena, panel, "ENA"))
tcga_ev <- evaluate_external("TCGA", t(logc_tca), y_tca, panel)
ext_tab$TCGA <- rbind(tcga_ev$train$tab, tcga_ev$cohort$tab)
gene_tabs$TCGA <- gene_tab(logc_tca, y_tca, panel, "TCGA")
Ptca <- tcga_ev$train$P
tt <- tryCatch(pROC::roc.test(pROC::roc(y_tca, Ptca[, best_model], levels = c(0, 1), direction = "<", quiet = TRUE),
                              pROC::roc(y_tca, Ptca[, "score"], levels = c(0, 1), direction = "<", quiet = TRUE), method = "delong"),
               error = function(e) NULL)
if (!is.null(tt)) cat("TCGA: DeLong test", best_model, "vs simple score, p =", signif(tt$p.value, 3), "\n")

sig_tabs <- list(sig_auc(scale(t(logc_ena)), y_ena, "ENA"), sig_auc(t(logc_tca), y_tca, "TCGA"))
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
for (e in EXT) {
  if (!file.exists(e$expr) || !file.exists(e$meta)) { message("Skipping ", e$name, " (files not found)"); next }
  d <- load_ext(e)
  cat(e$name, ": panel genes found", length(intersect(panel, colnames(d$X))), "of", length(panel),
      "| normal", sum(d$y == 0), "tumour", sum(d$y == 1), "\n")
  ev <- evaluate_external(d$name, d$X, d$y, panel)
  ext_tab[[d$name]] <- rbind(ev$train$tab, ev$cohort$tab)
  gene_tabs[[d$name]] <- gene_tab(t(d$X), d$y, panel, d$name)
  sig_tabs[[d$name]] <- sig_auc(d$X, d$y, d$name)
}
ext_all <- do.call(rbind, ext_tab); rownames(ext_all) <- NULL
write.csv(ext_all, file.path(OUT, "step7_external_validation.csv"), row.names = FALSE)
write.csv(do.call(rbind, gene_tabs), file.path(OUT, "step7_panel_gene_replication.csv"), row.names = FALSE)
sig_all <- do.call(rbind, sig_tabs); if (!is.null(sig_all)) write.csv(sig_all, file.path(OUT, "step5_published_signatures.csv"), row.names = FALSE)
print(ext_all[ext_all$scale == "train" & ext_all$dataset == "TCGA", c("model", "auc", "auc_lo", "auc_hi", "sens", "spec", "spec_lo", "spec_hi")])

## -------------- 8. PANEL SIZE CURVE, PURITY, CLINICAL SUBGROUPS
ks <- 2:min(15, length(sel_freq))
size_curve <- data.frame(k = ks, tcga_auc = sapply(ks, function(k)
  auc_rank(y_tca, locked_predict(names(sel_freq)[1:k], t(logc_tca), "train", models = "ridge")[, "ridge"])))
write.csv(size_curve, file.path(OUT, "step8_panel_size_curve.csv"), row.names = FALSE)
pdf_nc(file.path(OUT, "step8_panel_size_curve.pdf"), 6, 5)
plot(size_curve$k, size_curve$tcga_auc, type = "b", xlab = "Top-k genes by selection frequency", ylab = "TCGA AUC (ridge, ENA-trained)")
dev.off()

p_best <- Ptca[, best_model]; tum <- which(y_tca == 1)
if ("purity" %in% names(tcga_meta)) {
  pur <- as.numeric(tcga_meta$purity)
  hi  <- tum[which(pur[tum] >= median(pur[tum], na.rm = TRUE))]
  idx <- c(which(y_tca == 0), hi)
  missed <- tum[p_best[tum] < 0.5]; hit <- setdiff(tum, missed)
  purity_out <- data.frame(
    spearman_score_vs_purity = cor(Ptca[tum, "score"], pur[tum], method = "spearman", use = "complete.obs"),
    auc_normal_vs_highpurity_tumours = auc_rank(y_tca[idx], p_best[idx]),
    n_missed = length(missed), median_purity_missed = median(pur[missed], na.rm = TRUE),
    median_purity_detected = median(pur[hit], na.rm = TRUE),
    wilcox_p = tryCatch(wilcox.test(pur[missed], pur[hit])$p.value, error = function(e) NA))
  write.csv(purity_out, file.path(OUT, "step8_purity.csv"), row.names = FALSE); print(purity_out)
} else message("No 'purity' column in TCGA metadata: purity analysis skipped.")
vars <- intersect(c("stage", "msi", "site", "histology"), names(tcga_meta))
if (length(vars)) {
  sub_tab <- do.call(rbind, lapply(vars, function(v) {
    d <- data.frame(var = v, group = tcga_meta[[v]][tum], hit = p_best[tum] >= 0.5); d <- d[!is.na(d$group), ]
    a <- aggregate(hit ~ var + group, d, mean); names(a)[3] <- "tumour_sensitivity"
    a$n <- as.integer(table(d$group)[as.character(a$group)]); a
  }))
  write.csv(sub_tab, file.path(OUT, "step8_tcga_subgroup_sensitivity.csv"), row.names = FALSE); print(sub_tab)
}

## ------------------------- 9. CALIBRATION AND DECISION CURVE
# Done on ENA out-of-fold predictions (prevalence ~50%); TCGA prevalence (97% tumour) makes decision curves uninformative.
pr <- p1[, best_model]
brks <- unique(quantile(pr, 0:5 / 5)); bin <- cut(pr, brks, include.lowest = TRUE)
cal <- data.frame(pred = tapply(pr, bin, mean), obs = tapply(y_ena, bin, mean))
cat("Brier score (ENA out-of-fold,", best_model, "):", round(mean((pr - y_ena)^2), 4), "\n")
thr <- seq(0.05, 0.95, by = 0.05); n <- length(y_ena); prev <- mean(y_ena)
nb     <- sapply(thr, function(t) { tp <- sum(pr >= t & y_ena == 1); fp <- sum(pr >= t & y_ena == 0); tp / n - fp / n * t / (1 - t) })
nb_all <- prev - (1 - prev) * thr / (1 - thr)
pdf_nc(file.path(OUT, "step9_calibration_dca.pdf"), 10, 5); par(mfrow = c(1, 2))
plot(cal$pred, cal$obs, xlim = c(0, 1), ylim = c(0, 1), pch = 16, xlab = "Mean predicted probability", ylab = "Observed tumour fraction", main = "Calibration (ENA OOF)")
abline(0, 1, lty = 2)
plot(thr, nb, type = "l", lwd = 2, ylim = c(min(0, nb), max(nb, nb_all)), xlab = "Threshold probability", ylab = "Net benefit", main = "Decision curve (ENA OOF)")
lines(thr, nb_all, lty = 2); abline(h = 0, col = "grey50"); legend("topright", c("model", "treat all", "treat none"), lty = c(1, 2, 1), col = c("black", "black", "grey50"), cex = 0.8)
dev.off()

## -------------------------------------- 10. FINAL DESeq2 + SAVE
dds <- DESeq2::DESeqDataSetFromMatrix(round(ena_counts),
         data.frame(cohort = factor(cohort_ena), condition = factor(ena_meta$condition, levels = c("Normal", "Tumor")),
                    row.names = colnames(ena_counts)), design = ~ cohort + condition)
dds <- dds[rowSums(edgeR::cpm(ena_counts) >= 1) >= min(table(y_ena)), ]
dds <- DESeq2::DESeq(dds)
res <- as.data.frame(DESeq2::results(dds, contrast = c("condition", "Tumor", "Normal")))
res$ensembl_id <- rownames(res); res$symbol <- to_sym(res$ensembl_id)
res <- res[order(res$padj), ]
write.csv(res, file.path(OUT, "step10_deseq2_all_ENA.csv"), row.names = FALSE)

saveRDS(list(panel = panel, panel_symbols = to_sym(panel), panel_reduced = panel_reduced, freq = freq_df,
             nested_auc = nested_auc, leak = leak_tab, perm = perm, loco = loco_tab, external = ext_all,
             best_model = best_model, seed = SEED), file.path(OUT, "all_results.rds"))
sink(file.path(OUT, "sessionInfo.txt")); print(sessionInfo()); sink()
cat("\nDONE. All outputs are in the folder:", OUT, "\n")
