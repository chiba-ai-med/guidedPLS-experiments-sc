# =============================================================================
# [guidedPLS 1.3.1 re-computation] small fixed control: one R process per package
# version, identical inputs, every intermediate saved at full precision
# =============================================================================
# Usage: [GUIDEDPLS_LIB=<lib with 1.3.1>] Rscript src/v131_control.R <scenario_dir> <guide> <n_per_modality> <seed> <out.rds>
#   without GUIDEDPLS_LIB: the environment's own guidedPLS (1.2.0 = the version of the old runs)
#     -> guidedPLS() as called by the old scripts, and the OLD local aggregated-PCA code
#   with GUIDEDPLS_LIB:    guidedPLS 1.3.1 -> solver = "svd" and "qr", aggrPCA(proj = "unit" / "ls")
# The subset keeps every guide category (stratified, at least min(n_c, 5) cells per category),
# all features, and is drawn with base-R sample() under a fixed seed, so both processes
# get the same cells in the same order. Sparse matrices are never densified.
# =============================================================================
lib <- Sys.getenv("GUIDEDPLS_LIB")
suppressPackageStartupMessages({library(Matrix); if (nzchar(lib)) library(guidedPLS, lib.loc = lib) else library(guidedPLS)})
args <- commandArgs(trailingOnly = TRUE)
sdir <- args[1]; guide <- args[2]; n <- as.integer(args[3]); seed <- as.integer(args[4]); outf <- args[5]
ver <- as.character(packageVersion("guidedPLS"))
X1 <- readRDS(file.path(sdir, "X1.rds")); X2 <- readRDS(file.path(sdir, "X2.rds"))
m1 <- read.csv(file.path(sdir, "rna_meta.csv"),  stringsAsFactors = FALSE, check.names = FALSE)
m2 <- read.csv(file.path(sdir, "atac_meta.csv"), stringsAsFactors = FALSE, check.names = FALSE)
l1 <- as.character(m1[[paste0("guide_", guide)]]); l2 <- as.character(m2[[paste0("guide_", guide)]])
pick <- function(l, s) {
  set.seed(s); idx <- integer(0)
  for (g in sort(unique(l))) { w <- which(l == g)
    idx <- c(idx, w[sort(sample.int(length(w), max(min(length(w), 5L), min(length(w), round(n * length(w) / length(l))))))]) }
  sort(idx)
}
i1 <- if (n >= length(l1)) seq_along(l1) else pick(l1, seed); i2 <- if (n >= length(l2)) seq_along(l2) else pick(l2, seed + 1L)
X1 <- X1[i1, , drop = FALSE]; X2 <- X2[i2, , drop = FALSE]; l1 <- l1[i1]; l2 <- l2[i2]
lev <- sort(union(l1, l2))
onehot <- function(l) { Y <- matrix(0L, length(l), length(lev), dimnames = list(NULL, lev))
  Y[cbind(seq_along(l), match(l, lev))] <- 1L; Y }
Y1 <- onehot(l1); Y2 <- onehot(l2)
ns <- asNamespace("guidedPLS")
res <- list(version = ver, idx1 = i1, idx2 = i2, levels = lev, celltype1 = m1$celltype[i1], celltype2 = m2$celltype[i2],
            input_digest = c(sum(X1@x), sum(X2@x), length(X1@x), length(X2@x)))
init <- ns$.initguidedPLS(X1, X2, Y1, Y2, FALSE)
res$YX1 <- init$YX1; res$YX2 <- init$YX2                       # aggregated matrices (same code in both versions)
grab <- function(out) list(d = out$res$d, u = out$loadingYX1, v = out$loadingYX2,
                           s1 = as.matrix(out$scoreX1), s2 = as.matrix(out$scoreX2))
if (!nzchar(lib)) {
  set.seed(seed); res$gpls_old <- grab(guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2, cortest = FALSE, verbose = FALSE))
  # ---- OLD local Metadata-aggregated PCA, copied verbatim from src/rev_linear_methods.R (6c3d3ea) ----
  old_agg <- function(method) {
    prep <- function(X, Y) {
      nk <- colSums(Y)
      A  <- as.matrix(crossprod(Y, X)) / pmax(nk, 1)
      present <- nk > 0
      mu <- colMeans(A[present, , drop = FALSE])
      Ac <- sweep(A, 2, mu); Ac[!present, ] <- 0
      b  <- sqrt(sum(Ac^2))
      list(B = Ac / b, mu = mu, b = b)
    }
    shared <- colSums(Y1) > 0 & colSums(Y2) > 0
    a1 <- prep(X1, Y1[, shared, drop = FALSE]); a2 <- prep(X2, Y2[, shared, drop = FALSE])
    sv <- svd(cbind(a1$B, a2$B))
    k  <- min(sum(shared) - 1L, sum(sv$d > 1e-8 * sv$d[1]))
    p1 <- ncol(X1)
    project <- function(X, a, L) {
      Lk <- L[, seq_len(k), drop = FALSE]
      Lk <- if (grepl("_ls", method)) Lk %*% solve(crossprod(Lk)) else sweep(Lk, 2, sqrt(colSums(Lk^2)), "/")
      sweep(as.matrix(X %*% Lk), 2, as.vector(crossprod(Lk, a$mu))) / a$b
    }
    list(B1 = a1$B, B2 = a2$B, mu1 = a1$mu, mu2 = a2$mu, b1 = a1$b, b2 = a2$b, d = sv$d, k = k,
         L1 = sv$v[seq_len(p1), seq_len(k), drop = FALSE], L2 = sv$v[p1 + seq_len(ncol(X2)), seq_len(k), drop = FALSE],
         s1 = project(X1, a1, sv$v[seq_len(p1), , drop = FALSE]),
         s2 = project(X2, a2, sv$v[p1 + seq_len(ncol(X2)), , drop = FALSE]))
  }
  res$agg_unit_old <- old_agg("aggpca"); res$agg_ls_old <- old_agg("aggpca_ls")
} else {
  stopifnot(ver == "1.3.1")
  for (s in c("svd", "qr"))
    res[[paste0("gpls_", s)]] <- grab(guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2, cortest = FALSE, sumcor = FALSE, solver = s))
  shared <- colSums(Y1) > 0 & colSums(Y2) > 0
  for (p in c("unit", "ls")) {
    a <- aggrPCA(X1, X2, Y1, Y2, proj = p)                       # automatic k, for the record
    k_old <- min(sum(shared) - 1L, sum(a$d > 1e-8 * a$d[1]))
    o <- aggrPCA(X1, X2, Y1, Y2, k = k_old, proj = p)
    res[[paste0("agg_", p, "_new")]] <- list(mu1 = unname(o$mu1), mu2 = unname(o$mu2), b1 = o$b1, b2 = o$b2, d = o$d, k = o$k,
      k_auto = a$k, rank = o$rank, L1 = unname(o$L1), L2 = unname(o$L2), s1 = unname(o$scoreX1), s2 = unname(o$scoreX2),
      categories = o$categories)
  }
}
saveRDS(res, outf)
cat(sprintf("control %s/%s n=%d, guidedPLS %s -> %s\n", basename(sdir), guide, n, ver, outf))
