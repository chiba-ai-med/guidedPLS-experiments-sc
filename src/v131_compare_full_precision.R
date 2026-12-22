# =============================================================================
# [guidedPLS 1.3.1 re-computation] full-precision comparison where the old run kept
# binary output: guided-PLS loadings / singular values of the revision runs
# (loadings.rds of gpls and gpls_gam) and the main analysis (guidedpls.RData).
# =============================================================================
# Usage: Rscript src/v131_compare_full_precision.R <targets.csv> <old revision root> <new revision root> <new main root> <outdir>
# For gpls_raw the old loadings were not stored separately (same fit as gpls is NOT guaranteed
# bit-identical: it was a separate run), so only the gpls / gpls_gam fits are covered here;
# the CSV-level comparison of all keys is in src/v131_compare.py.
# Sign: one sign per component, common to both modalities. Null components (d_i/d_1 <= 1e-8 in the
# old fit) are compared as a subspace only. Main analysis: predictions with all components (as
# published) and with the non-null components only, using the code of src/run_guidedpls.R.
# =============================================================================
suppressPackageStartupMessages({library(RANN); library(Matrix)})
args <- commandArgs(trailingOnly = TRUE)
tg <- read.csv(args[1], stringsAsFactors = FALSE); oldr <- args[2]; newr <- args[3]; newm <- args[4]; outd <- args[5]
tol_ok <- function(a, b) all(abs(a - b) <= 1e-10 + 1e-8 * pmax(abs(a), abs(b)))
cmp <- function(uo, vo, do, un, vn, dn) {
  nn <- which(do > 1e-8 * do[1]); nul <- setdiff(seq_along(do), nn)
  sg <- sign(colSums(uo * un) + colSums(vo * vn)); sg[sg == 0] <- 1
  U <- sweep(un[, nn, drop = FALSE], 2, sg[nn], "*"); V <- sweep(vn[, nn, drop = FALSE], 2, sg[nn], "*")
  gap <- if (length(nn) > 1) min(abs(diff(do[nn]))) / do[1] else NA
  data.frame(n_comp = length(do), n_nonnull = length(nn),
    sv_identical = identical(do[nn], dn[nn]), sv_max_abs_diff = max(abs(do[nn] - dn[nn])), sv_max_rel_diff = max(abs(do[nn] - dn[nn]) / do[nn]),
    sv_within_tol = tol_ok(do[nn], dn[nn]), min_rel_gap = gap, n_sign_flips = sum(sg[nn] < 0),
    loading_rna_max_abs_diff = max(abs(U - uo[, nn])), loading_atac_max_abs_diff = max(abs(V - vo[, nn])),
    loading_rna_rel_frob = sqrt(sum((U - uo[, nn])^2)) / sqrt(sum(uo[, nn]^2)), loading_atac_rel_frob = sqrt(sum((V - vo[, nn])^2)) / sqrt(sum(vo[, nn]^2)),
    loading_within_tol = tol_ok(U, uo[, nn]) && tol_ok(V, vo[, nn]),
    # subspace of the non-null loadings: largest principal angle sine
    subspace_sin_rna = sqrt(max(0, 1 - min(svd(crossprod(uo[, nn], un[, nn]))$d)^2)),
    subspace_sin_atac = sqrt(max(0, 1 - min(svd(crossprod(vo[, nn], vn[, nn]))$d)^2)),
    null_sv_old = paste(signif(do[nul], 3), collapse = ";"), null_sv_new = paste(signif(dn[nul], 3), collapse = ";"),
    null_abs_cos_rna = if (length(nul)) paste(signif(abs(colSums(uo[, nul, drop = FALSE] * un[, nul, drop = FALSE])), 3), collapse = ";") else "",
    null_abs_cos_atac = if (length(nul)) paste(signif(abs(colSums(vo[, nul, drop = FALSE] * vn[, nul, drop = FALSE])), 3), collapse = ";") else "",
    stringsAsFactors = FALSE)
}
rv <- unique(tg[tg$block == "revision" & tg$method %in% c("gpls", "gpls_gam"), c("scenario", "guide", "method")])
res <- lapply(seq_len(nrow(rv)), function(i) {
  k <- rv[i, ]; fo <- file.path(oldr, "runs", k$scenario, k$guide, k$method, "loadings.rds"); fn <- file.path(newr, "runs", k$scenario, k$guide, k$method, "loadings.rds")
  if (!file.exists(fo) || !file.exists(fn)) return(cbind(k, status = "not_verified"))
  o <- readRDS(fo); n <- readRDS(fn)
  if (!identical(o$features1, n$features1) || !identical(o$features2, n$features2)) return(cbind(k, status = "feature order differs"))
  cbind(k, status = "compared", cmp(o$loadingYX1, o$loadingYX2, o$d, n$loadingYX1, n$loadingYX2, n$d))
})
allc <- unique(unlist(lapply(res, names)))
res <- do.call(rbind, lapply(res, function(d) { d[setdiff(allc, names(d))] <- NA; d[allc] }))
write.csv(res, file.path(outd, "revision", "diff_loadings_full_precision.csv"), row.names = FALSE)
cat(sprintf("revision loadings: %d fits compared, %d not; sv within tol %d, loadings within tol %d; max loading diff %.3g; max sv rel diff %.3g; min gap %.3g\n",
            sum(res$status == "compared"), sum(res$status != "compared"), sum(res$sv_within_tol, na.rm = TRUE), sum(res$loading_within_tol, na.rm = TRUE),
            max(c(res$loading_rna_max_abs_diff, res$loading_atac_max_abs_diff), na.rm = TRUE), max(res$sv_max_rel_diff, na.rm = TRUE), min(res$min_rel_gap, na.rm = TRUE)))

# ------------------------------- main analysis -------------------------------
mn <- tg[tg$block == "main", ]
vote <- function(idx, lab) apply(idx, 1, function(i) { tab <- table(lab[i]); names(tab)[which.max(tab)] })
conf <- function(idx, lab) apply(idx, 1, function(i) { tab <- table(lab[i]); max(tab) / sum(tab) })
rows <- list(); pc <- list()
for (i in seq_len(nrow(mn))) {
  ds <- mn$scenario[i]; cond <- mn$guide[i]
  eo <- new.env(); en <- new.env()
  load(file.path("output", ds, "guidedpls", cond, "guidedpls.RData"), envir = eo)
  load(file.path(newm, ds, "guidedpls", cond, "guidedpls.RData"), envir = en)
  o <- eo$out; n <- en$out
  rna <- read.csv(file.path("output", ds, "guidedpls_input", cond, "rna_metadata.csv"), stringsAsFactors = FALSE)
  atac <- read.csv(file.path("output", ds, "preprocess", "atac_metadata.csv"), stringsAsFactors = FALSE)
  lo <- read.csv(file.path("output", ds, "guidedpls", cond, "predicted_labels.csv"), stringsAsFactors = FALSE)
  ln <- read.csv(file.path(newm, ds, "guidedpls", cond, "predicted_labels.csv"), stringsAsFactors = FALSE)
  eb_o <- read.csv(file.path("output", ds, "guidedpls", cond, "embeddings.csv"), check.names = FALSE)
  eb_n <- read.csv(file.path(newm, ds, "guidedpls", cond, "embeddings.csv"), check.names = FALSE)
  k <- length(o$res$d); nn <- which(o$res$d > 1e-8 * o$res$d[1]); r_use <- min(18, ncol(o$scoreX1), ncol(o$scoreX2))
  stopifnot(identical(dim(o$scoreX1), dim(n$scoreX1)), identical(dim(o$scoreX2), dim(n$scoreX2)), nrow(lo) == nrow(ln))
  sg <- sign(colSums(o$loadingYX1 * n$loadingYX1) + colSums(o$loadingYX2 * n$loadingYX2)); sg[sg == 0] <- 1
  S1 <- sweep(n$scoreX1[, nn, drop = FALSE], 2, sg[nn], "*"); S2 <- sweep(n$scoreX2[, nn, drop = FALSE], 2, sg[nn], "*")
  gcols <- grep("^gPLS_", names(eb_o), value = TRUE)
  E <- sweep(as.matrix(eb_n[, gcols])[, nn, drop = FALSE], 2, sg[nn], "*")
  # predictions restricted to the SAME non-null components (legacy scaling, RANN, k = 11, voting rule)
  use <- intersect(seq_len(r_use), nn)
  pr <- function(x) { s1 <- apply(x$scoreX1, 2, scale)[, use, drop = FALSE]; s2 <- apply(x$scoreX2, 2, scale)[, use, drop = FALSE]
    vote(RANN::nn2(s1, s2, k = 11)$nn.idx, rna$celltype) }
  po <- pr(o); pn <- pr(n)
  truth <- atac$celltype; acc <- function(p) mean(p == truth, na.rm = TRUE)
  row <- cbind(data.frame(dataset = ds, condition = cond, n_rna = nrow(o$scoreX1), n_atac = nrow(o$scoreX2), r_use = r_use, stringsAsFactors = FALSE),
    cmp(o$loadingYX1, o$loadingYX2, o$res$d, n$loadingYX1, n$loadingYX2, n$res$d),
    data.frame(score_max_abs_diff_nonnull = max(abs(S1 - o$scoreX1[, nn]), abs(S2 - o$scoreX2[, nn])),
      score_rel_frob_nonnull = max(sqrt(sum((S1 - o$scoreX1[, nn])^2)) / sqrt(sum(o$scoreX1[, nn]^2)), sqrt(sum((S2 - o$scoreX2[, nn])^2)) / sqrt(sum(o$scoreX2[, nn]^2))),
      score_within_tol_nonnull = tol_ok(S1, o$scoreX1[, nn]) && tol_ok(S2, o$scoreX2[, nn]),
      embeddings_csv_max_abs_diff_nonnull = max(abs(E - as.matrix(eb_o[, gcols])[, nn, drop = FALSE])),
      embeddings_csv_ids_identical = identical(eb_o$cell_id, eb_n$cell_id) && identical(eb_o$modality, eb_n$modality),
      pred_mismatch_all_comps = sum(lo$predicted_celltype != ln$predicted_celltype), pred_mismatch_rate_all_comps = mean(lo$predicted_celltype != ln$predicted_celltype),
      conf_max_abs_diff_all_comps = max(abs(lo$prediction_score - ln$prediction_score)),
      nn_idx_rows_identical_all_comps = mean(rowSums(eo$idx != en$idx) == 0),
      pred_mismatch_nonnull_only = sum(po != pn), n_nonnull_used = length(use),
      acc_old_all = acc(lo$predicted_celltype), acc_new_all = acc(ln$predicted_celltype), acc_old_nonnull = acc(po), acc_new_nonnull = acc(pn),
      stringsAsFactors = FALSE))
  if (ds == "Organogenesis") {     # germ-layer evaluation, rule of src/build_org_fig4.R
    rna0 <- read.csv("output/Organogenesis/preprocess/rna_metadata.csv", stringsAsFactors = FALSE)
    ct2gl <- with(rna0, tapply(germ_layer, celltype, function(v) names(sort(table(v), decreasing = TRUE))[1]))
    tg_gl <- atac$Germ.layer
    row$germ_layer_acc_old <- mean(ct2gl[lo$predicted_celltype] == tg_gl, na.rm = TRUE)
    row$germ_layer_acc_new <- mean(ct2gl[ln$predicted_celltype] == tg_gl, na.rm = TRUE)
    row$germ_layer_pred_mismatch <- sum(ct2gl[lo$predicted_celltype] != ct2gl[ln$predicted_celltype], na.rm = TRUE)
  } else row$germ_layer_acc_old <- row$germ_layer_acc_new <- row$germ_layer_pred_mismatch <- NA
  rows[[i]] <- row
}
M <- do.call(rbind, rows); write.csv(M, file.path(outd, "main", "diff_main_analysis.csv"), row.names = FALSE)
# stored evaluation tables (src/evaluate.py), guided-PLS rows and untouched baseline rows
ev <- do.call(rbind, lapply(unique(mn$scenario), function(ds) {
  a <- read.csv(file.path("output", ds, "evaluation", "metrics.csv")); b <- read.csv(file.path(newm, ds, "evaluation", "metrics.csv"))
  stopifnot(identical(a$method, b$method))
  num <- setdiff(names(a), "method")
  do.call(rbind, lapply(num, function(cn) data.frame(dataset = ds, method = a$method, metric = cn, old = a[[cn]], new = b[[cn]], diff = b[[cn]] - a[[cn]])))
}))
write.csv(ev, file.path(outd, "main", "diff_main_metrics.csv"), row.names = FALSE)
pcf <- do.call(rbind, lapply(unique(mn$scenario), function(ds) {
  a <- read.csv(file.path("output", ds, "evaluation", "per_class_f1.csv"), check.names = FALSE); b <- read.csv(file.path(newm, ds, "evaluation", "per_class_f1.csv"), check.names = FALSE)
  key <- intersect(names(a), names(b)); key <- key[!sapply(a[key], is.numeric)]
  j <- merge(a, b, by = key, suffixes = c("_old", "_new"), all = TRUE); cbind(dataset = ds, j)
}))
write.csv(pcf, file.path(outd, "main", "diff_main_per_class_f1.csv"), row.names = FALSE)
print(M[, c("dataset", "condition", "n_comp", "n_nonnull", "sv_max_rel_diff", "loading_within_tol", "score_within_tol_nonnull", "pred_mismatch_all_comps",
            "pred_mismatch_nonnull_only", "acc_old_all", "acc_new_all", "germ_layer_acc_old", "germ_layer_acc_new")], digits = 6)
print(ev[!grepl("guidedpls", ev$method) & ev$diff != 0, ])
