# =============================================================================
# [guidedPLS 1.3.1 re-computation] main analysis: the guidedPLS() call of
# src/run_guidedpls.R with solver = "qr", run where guidedPLS 1.3.1 is installed
# (container ghcr.io/rikenbit/guidedpls:e6c1678, or GUIDEDPLS_LIB). Inputs are read
# exactly as in src/run_guidedpls.R; the kNN label transfer is then done by the
# unchanged code of src/run_guidedpls.R from the saved fit (10th argument).
# Usage: Rscript src/v131_main_fit.R <X1.mtx> <X2.mtx> <Y1.csv> <Y2.csv> <out.rds> [solver=qr]
# =============================================================================
lib <- Sys.getenv("GUIDEDPLS_LIB")
suppressPackageStartupMessages({library(Matrix); if (nzchar(lib)) library(guidedPLS, lib.loc = lib) else library(guidedPLS)})
stopifnot(as.character(packageVersion("guidedPLS")) == "1.3.1",
          if (nzchar(lib)) normalizePath(dirname(find.package("guidedPLS"))) == normalizePath(lib)
          else startsWith(find.package("guidedPLS"), "/usr/local/lib/R/"))
args <- commandArgs(trailingOnly = TRUE)
solver <- if (length(args) >= 6) args[6] else "qr"
t0 <- proc.time()[["elapsed"]]
X1 <- readMM(args[1]); X2 <- readMM(args[2])
if (!inherits(X1, "CsparseMatrix")) X1 <- as(X1, "CsparseMatrix")
if (!inherits(X2, "CsparseMatrix")) X2 <- as(X2, "CsparseMatrix")
Y1 <- as.matrix(read.csv(args[3], header = TRUE)); Y2 <- as.matrix(read.csv(args[4], header = TRUE))
t_read <- proc.time()[["elapsed"]] - t0
tf <- system.time(out <- guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2, cortest = FALSE, sumcor = FALSE,
                                   solver = solver, verbose = TRUE))[["elapsed"]]
si <- sessionInfo()
saveRDS(list(out = out, solver = solver, guidedPLS_version = as.character(packageVersion("guidedPLS")),
             guidedPLS_path = find.package("guidedPLS"), R_version = si$R.version$version.string, R_home = R.home(),
             BLAS = si$BLAS, LAPACK = si$LAPACK, container = Sys.getenv("SINGULARITY_CONTAINER"),
             omp_num_threads = Sys.getenv("OMP_NUM_THREADS"), read_seconds = t_read, fit_seconds = tf,
             dims = list(X1 = dim(X1), X2 = dim(X2), Y1 = dim(Y1), Y2 = dim(Y2))), args[5])
cat(sprintf("guidedPLS %s solver=%s: read %.1f s, fit %.2f s, d = %s\n", as.character(packageVersion("guidedPLS")),
            solver, t_read, tf, paste(signif(out$res$d, 6), collapse = ", ")))
