# =============================================================================
# [guidedPLS 1.3.1 re-computation] timing of ONE fit in ONE fresh R process
# =============================================================================
# Usage: [GUIDEDPLS_LIB=<lib with 1.3.1>] Rscript src/v131_bench.R <scenario_dir> <guide> <mode> <label> <rep> <order> <out.csv>
#   mode: gpls_default  guidedPLS() as called by the old scripts (1.2.0: dense p1 x p2 SVD)
#         gpls_svd      guidedPLS(solver = "svd")   (1.3.1)
#         gpls_qr       guidedPLS(solver = "qr")    (1.3.1)
#         agg_local_unit / agg_local_ls   old local Metadata-aggregated PCA (code of rev_linear_methods.R @ 6c3d3ea)
#         agg_pkg_unit / agg_pkg_ls       guidedPLS::aggrPCA() (1.3.1), k = old rule
# Reported per run: read time, warm-up time (same call on a 300-cell subset, to load code and BLAS),
# time of the timed call on the full, already loaded input (system.time elapsed and user+sys),
# total process time, and the peak resident set size of the process (VmHWM, kB) before and after
# the timed call. Appends one row to <out.csv>.
# =============================================================================
t_start <- proc.time()[["elapsed"]]
lib <- Sys.getenv("GUIDEDPLS_LIB")
suppressPackageStartupMessages({library(Matrix); if (nzchar(lib)) library(guidedPLS, lib.loc = lib) else library(guidedPLS)})
args <- commandArgs(trailingOnly = TRUE)
sdir <- args[1]; guide <- args[2]; mode <- args[3]; label <- args[4]; rep <- args[5]; ord <- args[6]; outf <- args[7]
hwm <- function() as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", grep("^VmHWM", readLines("/proc/self/status"), value = TRUE)))
ver <- as.character(packageVersion("guidedPLS"))
if (mode %in% c("gpls_svd", "gpls_qr", "agg_pkg_unit", "agg_pkg_ls")) stopifnot(ver == "1.3.1")
X1 <- readRDS(file.path(sdir, "X1.rds")); X2 <- readRDS(file.path(sdir, "X2.rds"))
m1 <- read.csv(file.path(sdir, "rna_meta.csv"),  stringsAsFactors = FALSE, check.names = FALSE)
m2 <- read.csv(file.path(sdir, "atac_meta.csv"), stringsAsFactors = FALSE, check.names = FALSE)
l1 <- as.character(m1[[paste0("guide_", guide)]]); l2 <- as.character(m2[[paste0("guide_", guide)]])
lev <- sort(union(l1, l2))
onehot <- function(l) { Y <- matrix(0L, length(l), length(lev), dimnames = list(NULL, lev)); Y[cbind(seq_along(l), match(l, lev))] <- 1L; Y }
Y1 <- onehot(l1); Y2 <- onehot(l2)
t_read <- proc.time()[["elapsed"]] - t_start
old_agg <- function(X1, X2, Y1, Y2, method) {      # verbatim logic of src/rev_linear_methods.R (6c3d3ea)
  prep <- function(X, Y) { nk <- colSums(Y); A <- as.matrix(crossprod(Y, X)) / pmax(nk, 1); present <- nk > 0
    mu <- colMeans(A[present, , drop = FALSE]); Ac <- sweep(A, 2, mu); Ac[!present, ] <- 0; b <- sqrt(sum(Ac^2)); list(B = Ac / b, mu = mu, b = b) }
  shared <- colSums(Y1) > 0 & colSums(Y2) > 0
  a1 <- prep(X1, Y1[, shared, drop = FALSE]); a2 <- prep(X2, Y2[, shared, drop = FALSE])
  sv <- svd(cbind(a1$B, a2$B)); k <- min(sum(shared) - 1L, sum(sv$d > 1e-8 * sv$d[1])); p1 <- ncol(X1)
  project <- function(X, a, L) { Lk <- L[, seq_len(k), drop = FALSE]
    Lk <- if (grepl("_ls", method)) Lk %*% solve(crossprod(Lk)) else sweep(Lk, 2, sqrt(colSums(Lk^2)), "/")
    sweep(as.matrix(X %*% Lk), 2, as.vector(crossprod(Lk, a$mu))) / a$b }
  list(Z1 = project(X1, a1, sv$v[seq_len(p1), , drop = FALSE]), Z2 = project(X2, a2, sv$v[p1 + seq_len(ncol(X2)), , drop = FALSE]), d = sv$d)
}
run <- function(X1, X2, Y1, Y2) switch(mode,
  gpls_default = guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2, cortest = FALSE, verbose = FALSE),
  gpls_svd = guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2, cortest = FALSE, sumcor = FALSE, solver = "svd"),
  gpls_qr  = guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2, cortest = FALSE, sumcor = FALSE, solver = "qr"),
  agg_local_unit = old_agg(X1, X2, Y1, Y2, "aggpca"), agg_local_ls = old_agg(X1, X2, Y1, Y2, "aggpca_ls"),
  agg_pkg_unit = aggrPCA(X1, X2, Y1, Y2, k = min(sum(colSums(Y1) > 0 & colSums(Y2) > 0) - 1L, ncol(Y1) - 1L), proj = "unit"),
  agg_pkg_ls   = aggrPCA(X1, X2, Y1, Y2, k = min(sum(colSums(Y1) > 0 & colSums(Y2) > 0) - 1L, ncol(Y1) - 1L), proj = "ls"),
  stop("unknown mode"))
# warm-up on a small stratified subset with a FEW features (loads code paths / BLAS; cheap for every mode)
set.seed(1); w1 <- unlist(lapply(split(seq_along(l1), l1), function(i) i[seq_len(min(length(i), 60))])); w2 <- unlist(lapply(split(seq_along(l2), l2), function(i) i[seq_len(min(length(i), 60))]))
f1 <- seq_len(min(ncol(X1), 500)); f2 <- seq_len(min(ncol(X2), 500))
t_warm <- system.time(invisible(run(X1[w1, f1], X2[w2, f2], Y1[w1, , drop = FALSE], Y2[w2, , drop = FALSE])))[["elapsed"]]
invisible(gc()); h0 <- hwm()
st <- system.time(out <- run(X1, X2, Y1, Y2))
h1 <- hwm()
d <- if (grepl("^gpls", mode)) out$res$d else out$d
si <- sessionInfo()
row <- data.frame(label = label, scenario = basename(sdir), guide = guide, mode = mode, rep = rep, order = ord,
  guidedPLS_version = ver, R_version = si$R.version$version.string, BLAS = basename(si$BLAS), in_container = nzchar(Sys.getenv("SINGULARITY_CONTAINER")),
  omp_threads = Sys.getenv("OMP_NUM_THREADS"), n1 = nrow(X1), n2 = nrow(X2), p1 = ncol(X1), p2 = ncol(X2), K = length(lev),
  read_seconds = t_read, warmup_seconds = t_warm, fit_elapsed = st[["elapsed"]], fit_cpu = st[["user.self"]] + st[["sys.self"]],
  process_seconds = proc.time()[["elapsed"]] - t_start, peak_rss_before_fit_mb = h0 / 1024, peak_rss_mb = h1 / 1024,
  d1 = d[1], d2 = d[2], time_stamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stringsAsFactors = FALSE)
write.table(row, outf, sep = ",", row.names = FALSE, col.names = !file.exists(outf), append = file.exists(outf), qmethod = "double")
cat(sprintf("%s %s %s rep %s: fit %.2f s, peak RSS %.0f MB\n", label, basename(sdir), mode, rep, st[["elapsed"]], h1 / 1024))
