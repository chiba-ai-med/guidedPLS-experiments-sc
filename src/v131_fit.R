# =============================================================================
# [guidedPLS 1.3.1 re-computation] fits that replace the conditions which depended
# on guidedPLS() 1.2.0 or on the local Metadata-aggregated PCA implementation
# =============================================================================
# Usage: [GUIDEDPLS_LIB=<R library holding guidedPLS 1.3.1>] \
#        Rscript src/v131_fit.R <scenario_dir> <guide> <family> <runs_out> <seed> <old_runs>
#
# family (one fit each; derived conditions only differ in post-processing):
#   gpls        guidedPLS(..., cortest=FALSE, sumcor=FALSE, solver="qr")
#                 -> gpls      all k components, per-modality column z-scoring (legacy)
#                 -> gpls_raw  non-null components (d_i / d_1 > 1e-8), raw scores
#               (gpls_rank is derived from gpls by src/rev_truncate_rank.py, as before)
#   gpls_gam    same call with X2 := G2.rds filtered as before -> gpls_gam (all comps, z-scored)
#   aggpca_unit guidedPLS::aggrPCA(..., k = <old k>, proj = "unit") -> aggpca, aggpca_z
#   aggpca_ls   guidedPLS::aggrPCA(..., k = <old k>, proj = "ls")   -> aggpca_ls, aggpca_ls_z
#
# Inputs (X1.rds, X2.rds / G2.rds, *_meta.csv) are the existing scenario files, read-only.
# <old_runs> (output/revision/runs) is only read: the old number of components of the
# aggregated-PCA runs is taken from the stored info.json and checked against the old rule
# k = min(#shared categories - 1, sum(d > 1e-8 * d[1])).
# Nothing is written outside <runs_out>/<scenario>/<guide>/.
# =============================================================================
# guidedPLS 1.3.1 comes from the container ghcr.io/rikenbit/guidedpls:e6c1678 (Snakemake
# --use-singularity; tag = commit of release v1.3.1) or, when GUIDEDPLS_LIB is set, from that
# separate R library (CRAN 1.3.1; used for the controls and timings in the conda environment).
# The job stops unless the package that was actually loaded is 1.3.1 from the expected place.
lib <- Sys.getenv("GUIDEDPLS_LIB")
suppressPackageStartupMessages({library(Matrix); if (nzchar(lib)) library(guidedPLS, lib.loc = lib) else library(guidedPLS)})
stopifnot(as.character(packageVersion("guidedPLS")) == "1.3.1",
          if (nzchar(lib)) normalizePath(dirname(find.package("guidedPLS"))) == normalizePath(lib)
          else startsWith(find.package("guidedPLS"), "/usr/local/lib/R/"))
args <- commandArgs(trailingOnly = TRUE)
sdir <- args[1]; guide <- args[2]; family <- args[3]; runs_out <- args[4]
seed <- as.integer(args[5]); old_runs <- args[6]
set.seed(seed)
t0 <- proc.time()[["elapsed"]]
scen <- basename(normalizePath(sdir))
outdir <- function(m) { d <- file.path(runs_out, scen, guide, m); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }
stopifnot(!startsWith(normalizePath(runs_out, mustWork = FALSE), normalizePath(old_runs)))

X1 <- readRDS(file.path(sdir, "X1.rds"))
X2 <- readRDS(file.path(sdir, if (family == "gpls_gam") "G2.rds" else "X2.rds"))
if (family == "gpls_gam") X2 <- X2[, Matrix::colSums(X2 > 0) >= 10, drop = FALSE]
m1 <- read.csv(file.path(sdir, "rna_meta.csv"),  stringsAsFactors = FALSE, check.names = FALSE)
m2 <- read.csv(file.path(sdir, "atac_meta.csv"), stringsAsFactors = FALSE, check.names = FALSE)
l1 <- as.character(m1[[paste0("guide_", guide)]]); l2 <- as.character(m2[[paste0("guide_", guide)]])
stopifnot(nrow(X1) == length(l1), nrow(X2) == length(l2))
lev <- sort(union(l1, l2))
onehot <- function(l) { Y <- matrix(0L, length(l), length(lev), dimnames = list(NULL, lev))
  Y[cbind(seq_along(l), match(l, lev))] <- 1L; Y }
Y1 <- onehot(l1); Y2 <- onehot(l2)
sc <- function(Z) { Z <- apply(Z, 2, scale); Z[!is.finite(Z)] <- 0; Z }   # as kNNWarping (legacy)
t_read <- proc.time()[["elapsed"]] - t0

si <- sessionInfo()
base <- list(guide = guide, n_categories = length(lev),
             class_sizes_rna = as.list(setNames(colSums(Y1), lev)),
             class_sizes_atac = as.list(setNames(colSums(Y2), lev)),
             n1 = nrow(X1), n2 = nrow(X2), p1 = ncol(X1), p2 = ncol(X2), seed = seed,
             guidedPLS_version = as.character(packageVersion("guidedPLS")),
             guidedPLS_path = find.package("guidedPLS"), R_version = si$R.version$version.string,
             R_home = R.home(), Matrix_version = as.character(packageVersion("Matrix")),
             in_container = nzchar(Sys.getenv("SINGULARITY_CONTAINER")), container = Sys.getenv("SINGULARITY_CONTAINER"),
             BLAS = si$BLAS, LAPACK = si$LAPACK, fit_family = family,
             omp_num_threads = Sys.getenv("OMP_NUM_THREADS"), openblas_num_threads = Sys.getenv("OPENBLAS_NUM_THREADS"),
             read_seconds = t_read)
emit <- function(method, Z1, Z2, info) {
  d <- outdir(method); info$method <- method; info$dims <- ncol(Z1)
  info$seconds <- proc.time()[["elapsed"]] - t0          # whole job so far (shared by derived conditions)
  write.csv(Z1, file.path(d, "Z1.csv"), row.names = FALSE)
  write.csv(Z2, file.path(d, "Z2.csv"), row.names = FALSE)
  writeLines(jsonlite::toJSON(info, auto_unbox = TRUE, digits = 10, pretty = TRUE), file.path(d, "info.json"))
  cat(sprintf("%s / %s / %s: %d dims\n", scen, guide, method, ncol(Z1)))
}

if (family %in% c("gpls", "gpls_gam")) {
  tf <- system.time(out <- guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2, cortest = FALSE, sumcor = FALSE,
                                     solver = "qr", verbose = FALSE))[["elapsed"]]
  d <- out$res$d
  info <- c(base, list(solver = "qr", fit_seconds = tf, singular_values = d))
  S1 <- as.matrix(out$scoreX1); S2 <- as.matrix(out$scoreX2)
  stopifnot(all(is.finite(S1)), all(is.finite(S2)))
  emit(family, sc(S1), sc(S2), info)
  saveRDS(list(loadingYX1 = out$loadingYX1, loadingYX2 = out$loadingYX2, d = d, scoreX1 = S1, scoreX2 = S2,
               features1 = colnames(X1), features2 = colnames(X2)), file.path(outdir(family), "loadings.rds"))
  if (family == "gpls") {
    keep <- which(d > 1e-8 * d[1])
    emit("gpls_raw", S1[, keep, drop = FALSE], S2[, keep, drop = FALSE], info)
  }
} else if (family %in% c("aggpca_unit", "aggpca_ls")) {
  proj <- sub("aggpca_", "", family); m <- if (proj == "ls") "aggpca_ls" else "aggpca"
  shared <- colSums(Y1) > 0 & colSums(Y2) > 0
  old_info <- jsonlite::fromJSON(file.path(old_runs, scen, guide, m, "info.json"))
  k_old <- as.integer(old_info$dims)
  wmsg <- character(0)
  tf <- system.time(out <- withCallingHandlers(
    aggrPCA(X1, X2, Y1, Y2, k = k_old, proj = proj),
    warning = function(w) { wmsg <<- c(wmsg, conditionMessage(w)); invokeRestart("muffleWarning") }))[["elapsed"]]
  # old rule for the number of components, re-derived from the new singular values
  k_rule <- min(sum(shared) - 1L, sum(out$d > 1e-8 * out$d[1]))
  stopifnot(out$k == k_old, k_rule == k_old, identical(out$categories$category[out$categories$used], lev[shared]))
  Z1 <- out$scoreX1; Z2 <- out$scoreX2; dimnames(Z1) <- dimnames(Z2) <- NULL
  stopifnot(all(is.finite(Z1)), all(is.finite(Z2)))
  cen <- function(Z, Y) crossprod(Y[, shared, drop = FALSE], Z) / colSums(Y)[shared]
  info <- c(base, list(proj = proj, fit_seconds = tf, n_categories_shared = sum(shared),
                       k_old = k_old, k_old_rule_on_new_d = k_rule, k_used = out$k, package_rank = out$rank,
                       categories_used = out$categories$category[out$categories$used],
                       warnings = paste(wmsg, collapse = " | "),
                       max_centroid_diff = max(abs(cen(Z1, Y1) - cen(Z2, Y2))),
                       singular_values = out$d, block_norm_rna = out$b1, block_norm_atac = out$b2))
  if (proj == "ls") stopifnot(info$max_centroid_diff < 1e-6 * max(abs(Z1)))   # before any z-scoring, old criterion
  emit(m, Z1, Z2, info)
  emit(paste0(m, "_z"), sc(Z1), sc(Z2), info)
} else stop("unknown family: ", family)
cat(sprintf("%s / %s / %s done: fit %.2f s, job %.1f s\n", scen, guide, family, tf, proc.time()[["elapsed"]] - t0))
