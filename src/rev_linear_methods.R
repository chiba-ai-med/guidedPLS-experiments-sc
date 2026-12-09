# =============================================================================
# [Revision BIOINF-2026-2613] guided-PLS, its variants, and linear baselines
# =============================================================================
# Usage: Rscript src/rev_linear_methods.R <scenario_dir> <guide> <method> <outdir> <seed> [npc]
#
# Every method receives ONLY: X1 (RNA), X2 (ATAC peaks) and the guide labels of
# both modalities (column guide_<guide> of rna_meta.csv / atac_meta.csv). The
# evaluation label `celltype` is never read here.
#
# method:
#   gpls            guidedPLS::guidedPLS() exactly as in src/run_guidedpls.R
#                   (all k = #categories components, per-modality column scaling)
#   gpls_raw        the same guidedPLS() call; numerically null components dropped
#                   (d = K - 1) and scores used WITHOUT the per-modality z-scoring,
#                   i.e. the post-processing used in guidedPLS-experiments-sim and
#                   for aggpca / aggpca_ls here (added 2026-12-09 so that guided-PLS
#                   and aggregated PCA can be compared under identical post-processing)
#   gpls_classmean  VARIANT (not the published definition): class sums replaced by
#   gpls_classsqrt  class means (sum / n_c) or sum / sqrt(n_c) before the SVD
#   gpls_gam        EXPLORATORY: gpls with X2 := gene-activity matrix (G2.rds)
#   centroid        metadata-only signal averaging: cells are scored against the
#                   per-category aggregated profiles (the matrices Y'X that enter
#                   guided-PLS), WITHOUT the cross-modal SVD
#   pca             per-modality PCA, no alignment (negative control)
#   pca_procrustes  per-modality PCA + orthogonal Procrustes on category centroids
#   gcca            metadata-guided CCA on per-modality PCs (whitened), i.e. the
#                   guided-PLS objective under unit-variance constraints
#                   (ARCHIVED 2026-12-09: kept for the record, no longer part of
#                   the method comparison; see report/revision/RESULTS.md)
#   aggpca          Metadata-aggregated PCA, same formulation as fit_aggpca() in
#   aggpca_ls       guidedPLS-experiments-sim (src/revision/methods.R, docs/
#                   revision_methods_formulation.md section 3): category means ->
#                   centre across categories -> scale each block to unit Frobenius
#                   norm -> SVD of [B1 B2] -> split loadings -> project the cells.
#                   aggpca: unit-norm block loadings; aggpca_ls: least-squares
#                   projection Z = X~ L (L'L)^-1 (category centroids of the two
#                   modalities coincide exactly). d = K - 1 components, scores
#                   are used as they are (no per-modality z-scoring), as in sim.
#   aggpca_z        same scores, followed by the per-modality z-scoring that this
#   aggpca_ls_z     repository applies to guided-PLS scores (sensitivity check)
#
# Output: <outdir>/Z1.csv, Z2.csv (cells x dims, scenario order, ready for
# Euclidean kNN), info.json (dims, singular values, class sizes, timings).
# =============================================================================
suppressPackageStartupMessages({library(guidedPLS); library(Matrix); library(irlba)})
args <- commandArgs(trailingOnly = TRUE)
sdir <- args[1]; guide <- args[2]; method <- args[3]; outdir <- args[4]
seed <- as.integer(args[5]); npc <- if (length(args) >= 6) as.integer(args[6]) else 30L
set.seed(seed)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
t0 <- proc.time()[["elapsed"]]

X1 <- readRDS(file.path(sdir, "X1.rds"))
X2 <- readRDS(file.path(sdir, if (method == "gpls_gam") "G2.rds" else "X2.rds"))
if (method == "gpls_gam") X2 <- X2[, Matrix::colSums(X2 > 0) >= 10, drop = FALSE]
m1 <- read.csv(file.path(sdir, "rna_meta.csv"),  stringsAsFactors = FALSE, check.names = FALSE)
m2 <- read.csv(file.path(sdir, "atac_meta.csv"), stringsAsFactors = FALSE, check.names = FALSE)
l1 <- as.character(m1[[paste0("guide_", guide)]]); l2 <- as.character(m2[[paste0("guide_", guide)]])
stopifnot(nrow(X1) == length(l1), nrow(X2) == length(l2))
lev <- sort(union(l1, l2))
onehot <- function(l) { Y <- matrix(0L, length(l), length(lev), dimnames = list(NULL, lev))
  Y[cbind(seq_along(l), match(l, lev))] <- 1L; Y }
Y1 <- onehot(l1); Y2 <- onehot(l2)
sc <- function(Z) { Z <- apply(Z, 2, scale); Z[!is.finite(Z)] <- 0; Z }   # as kNNWarping

# class sums of row-standardised X: the matrix Y'X used inside guidedPLS (before
# its final column scaling), optionally re-weighted by class size.
class_agg <- function(X, Y, norm = "sum") {
  mu <- Matrix::rowMeans(X)
  s  <- sqrt(pmax((Matrix::rowSums(X^2) - ncol(X) * mu^2) / (ncol(X) - 1), 0))
  Yw <- Y / s
  S  <- as.matrix(crossprod(Yw, X)) - as.vector(crossprod(Yw, mu))      # I x p
  n  <- colSums(Y)
  if (norm == "mean") S <- S / pmax(n, 1)
  if (norm == "sqrt") S <- S / sqrt(pmax(n, 1))
  S <- scale(S, center = TRUE, scale = TRUE); S[!is.finite(S)] <- 0
  S
}
# SVD of M = A'B (p1 x p2, rank <= I) through thin QR factors (exact, no p1 x p2 matrix)
svd_cross <- function(A, B) {
  qa <- qr(t(A)); qb <- qr(t(B))
  s <- svd(qr.R(qa) %*% t(qr.R(qb)))
  list(u = qr.Q(qa) %*% s$u, v = qr.Q(qb) %*% s$v, d = s$d)
}
pcs <- function(X, k) {
  cm <- Matrix::colMeans(X)
  sd <- sqrt(pmax(Matrix::colMeans(X^2) - cm^2, 1e-12))
  s <- irlba(X, nv = k, center = cm, scale = sd)
  s$u %*% diag(s$d)
}

info <- list(method = method, guide = guide, n_categories = length(lev),
             class_sizes_rna = as.list(setNames(colSums(Y1), lev)),
             class_sizes_atac = as.list(setNames(colSums(Y2), lev)),
             n1 = nrow(X1), n2 = nrow(X2), p1 = ncol(X1), p2 = ncol(X2), seed = seed)

if (method %in% c("gpls", "gpls_gam", "gpls_raw")) {
  out <- guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2, cortest = FALSE, verbose = FALSE)
  if (method == "gpls_raw") {
    keep <- which(out$res$d > 1e-8 * out$res$d[1])
    Z1 <- as.matrix(out$scoreX1)[, keep, drop = FALSE]; Z2 <- as.matrix(out$scoreX2)[, keep, drop = FALSE]
  } else { Z1 <- sc(out$scoreX1); Z2 <- sc(out$scoreX2) }
  info$singular_values <- out$res$d
  saveRDS(list(loadingYX1 = out$loadingYX1, loadingYX2 = out$loadingYX2, d = out$res$d,
               features1 = colnames(X1), features2 = colnames(X2)),
          file.path(outdir, "loadings.rds"))
} else if (method %in% c("gpls_classmean", "gpls_classsqrt", "gpls_reimpl")) {
  norm <- c(gpls_classmean = "mean", gpls_classsqrt = "sqrt", gpls_reimpl = "sum")[[method]]
  s <- svd_cross(class_agg(X1, Y1, norm), class_agg(X2, Y2, norm))
  Z1 <- sc(as.matrix(X1 %*% s$u)); Z2 <- sc(as.matrix(X2 %*% s$v))
  info$singular_values <- s$d
} else if (method == "centroid") {
  A <- class_agg(X1, Y1); B <- class_agg(X2, Y2)
  Z1 <- sc(as.matrix(X1 %*% t(A))); Z2 <- sc(as.matrix(X2 %*% t(B)))
} else if (method %in% c("pca", "pca_procrustes", "gcca")) {
  P1 <- pcs(X1, npc); P2 <- pcs(X2, npc)
  if (method == "pca") {
    Z1 <- sc(P1); Z2 <- sc(P2)
  } else if (method == "pca_procrustes") {
    P1 <- P1 / sqrt(mean(rowSums(P1^2))); P2 <- P2 / sqrt(mean(rowSums(P2^2)))
    both <- which(colSums(Y1) > 0 & colSums(Y2) > 0)
    C1 <- (t(Y1) %*% P1 / pmax(colSums(Y1), 1))[both, , drop = FALSE]
    C2 <- (t(Y2) %*% P2 / pmax(colSums(Y2), 1))[both, , drop = FALSE]
    c1 <- colMeans(C1); c2 <- colMeans(C2)
    s <- svd(crossprod(sweep(C1, 2, c1), sweep(C2, 2, c2)))
    R <- s$u %*% t(s$v)                       # argmin ||(C1 - c1) R - (C2 - c2)||_F
    Z1 <- sweep(P1, 2, c1) %*% R; Z2 <- sweep(P2, 2, c2)
    info$singular_values <- s$d
  } else {
    W1 <- sc(P1); W2 <- sc(P2)                # PCs are uncorrelated -> whitening
    Yc1 <- scale(Y1, center = TRUE, scale = FALSE); Yc2 <- scale(Y2, center = TRUE, scale = FALSE)
    s <- svd(crossprod(W1, Yc1) %*% crossprod(Yc2, W2))
    k <- min(length(lev), npc)
    Z1 <- sc(W1 %*% s$u[, seq_len(k), drop = FALSE]); Z2 <- sc(W2 %*% s$v[, seq_len(k), drop = FALSE])
    info$singular_values <- s$d[seq_len(k)]
  }
  info$npc <- npc
} else if (method %in% c("aggpca", "aggpca_ls", "aggpca_z", "aggpca_ls_z")) {
  prep <- function(X, Y) {
    nk <- colSums(Y)
    A  <- as.matrix(crossprod(Y, X)) / pmax(nk, 1)        # K x p category means
    present <- nk > 0
    mu <- colMeans(A[present, , drop = FALSE])             # unweighted mean of category means
    Ac <- sweep(A, 2, mu); Ac[!present, ] <- 0             # empty categories do not contribute
    b  <- sqrt(sum(Ac^2))
    list(B = Ac / b, mu = mu, b = b)
  }
  # porting spec (sim docs/revision_simulation_summary.md section 11, item 6): categories
  # present in only one modality are excluded from the means and the SVD
  shared <- colSums(Y1) > 0 & colSums(Y2) > 0
  info$n_categories_shared <- sum(shared)
  a1 <- prep(X1, Y1[, shared, drop = FALSE]); a2 <- prep(X2, Y2[, shared, drop = FALSE])
  sv <- svd(cbind(a1$B, a2$B))                             # K x (p1 + p2)
  k  <- min(sum(shared) - 1L, sum(sv$d > 1e-8 * sv$d[1]))  # rank <= K - 1
  p1 <- ncol(X1)
  project <- function(X, a, L) {                           # ((X - 1 mu') / b) %*% L~, X kept sparse
    Lk <- L[, seq_len(k), drop = FALSE]
    Lk <- if (grepl("_ls", method)) Lk %*% solve(crossprod(Lk)) else sweep(Lk, 2, sqrt(colSums(Lk^2)), "/")
    sweep(as.matrix(X %*% Lk), 2, as.vector(crossprod(Lk, a$mu))) / a$b
  }
  Z1 <- project(X1, a1, sv$v[seq_len(p1), , drop = FALSE])
  Z2 <- project(X2, a2, sv$v[p1 + seq_len(ncol(X2)), , drop = FALSE])
  # sim test T6: with the LS projection the category centroids of both modalities coincide
  cen <- function(Z, Y) crossprod(Y[, shared, drop = FALSE], Z) / colSums(Y)[shared]
  info$max_centroid_diff <- max(abs(cen(Z1, Y1) - cen(Z2, Y2)))
  if (grepl("_ls", method)) stopifnot(info$max_centroid_diff < 1e-6 * max(abs(Z1)))
  if (grepl("_z$", method)) { Z1 <- sc(Z1); Z2 <- sc(Z2) }
  info$singular_values <- sv$d; info$block_norm_rna <- a1$b; info$block_norm_atac <- a2$b
} else stop("unknown method: ", method)

info$dims <- ncol(Z1)
info$seconds <- proc.time()[["elapsed"]] - t0
write.csv(Z1, file.path(outdir, "Z1.csv"), row.names = FALSE)
write.csv(Z2, file.path(outdir, "Z2.csv"), row.names = FALSE)
writeLines(jsonlite::toJSON(info, auto_unbox = TRUE, digits = 10, pretty = TRUE),
           file.path(outdir, "info.json"))
cat(sprintf("%s / %s / %s: %d dims, %.1f s\n", basename(sdir), guide, method, ncol(Z1), info$seconds))
