# =============================================================================
# [Final revision, guidedPLS 1.3.1] guided-PLS label transfer on the valid
# components only (main analysis: PBMC germlayer, Organogenesis stage).
# One process: read -> guidedPLS(solver = "qr") -> keep d_i/d_1 > 1e-8 ->
# per-modality standardisation -> kNN (RNA reference, ATAC query) -> write.
# The same column set is used for prediction, the embedding file (UMAP input)
# and everything derived from them.
#
# Usage: Rscript src/final_gpls_rank.R <guidedpls_input_dir> <preprocess_dir> <outdir> <k> [fit.rds]
#   fit.rds (optional): reuse a guidedPLS() result written by src/v131_main_fit.R
#   instead of fitting (used to check that an independent fit gives the same labels).
# The guidedPLS library is taken from GUIDEDPLS_LIB if set (must be 1.3.1).
# No random numbers are used (RANN::nn2 is an exact search).
# Writes: predicted_labels.csv, predicted_labels_all_components.csv (check only),
#   embeddings.csv (raw scores, valid columns), scores.rds, selection.json, timing.csv
# =============================================================================
suppressPackageStartupMessages({ library(RANN); library(Matrix); library(jsonlite) })
source("src/final_rank_utils.R")
args <- commandArgs(trailingOnly = TRUE)
in_dir <- args[1]; pre_dir <- args[2]; outdir <- args[3]; k_nn <- as.integer(args[4])
fit_rds <- if (length(args) >= 5) args[5] else NA
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tm <- list(); t0 <- proc.time()[["elapsed"]]; lap <- function(name) { t1 <- proc.time()[["elapsed"]]; tm[[name]] <<- t1 - t0; t0 <<- t1 }

# --- read ---------------------------------------------------------------------
X1 <- readMM(file.path(in_dir, "X1.mtx")); X2 <- readMM(file.path(in_dir, "X2.mtx"))
if (!inherits(X1, "CsparseMatrix")) X1 <- as(X1, "CsparseMatrix")
if (!inherits(X2, "CsparseMatrix")) X2 <- as(X2, "CsparseMatrix")
Y1 <- as.matrix(read.csv(file.path(in_dir, "Y1.csv"), header = TRUE)); Y2 <- as.matrix(read.csv(file.path(in_dir, "Y2.csv"), header = TRUE))
rna_in <- read.csv(file.path(in_dir, "rna_metadata.csv"), stringsAsFactors = FALSE)
rna <- read.csv(file.path(pre_dir, "rna_metadata.csv"), stringsAsFactors = FALSE); atac <- read.csv(file.path(pre_dir, "atac_metadata.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(X1) == nrow(Y1), nrow(X2) == nrow(Y2), nrow(X1) == nrow(rna), nrow(X2) == nrow(atac))
check_row_ids(rna_in$cell_id, rna$cell_id, "RNA (guidedpls_input vs preprocess)")
f_atac_in <- file.path(in_dir, "atac_metadata.csv")
if (file.exists(f_atac_in)) check_row_ids(read.csv(f_atac_in, stringsAsFactors = FALSE)$cell_id, atac$cell_id, "ATAC (guidedpls_input vs preprocess)")
lap("read_s")

# --- fit ----------------------------------------------------------------------
if (is.na(fit_rds)) {
  lib <- Sys.getenv("GUIDEDPLS_LIB", NA)
  if (is.na(lib)) suppressPackageStartupMessages(library(guidedPLS)) else suppressPackageStartupMessages(library(guidedPLS, lib.loc = lib))
  gver <- as.character(packageVersion("guidedPLS")); gpath <- find.package("guidedPLS")
  stopifnot(gver == "1.3.1")
  log <- capture.output(out <- guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2, cortest = FALSE, sumcor = FALSE, solver = "qr", verbose = TRUE))
  solver_line <- grep("solver", log, value = TRUE); solver_used <- sub(".*solver: *([a-z]+).*", "\\1", solver_line[1])
  stopifnot(length(solver_line) >= 1, solver_used == "qr")
  fit_source <- "fitted in this process"
} else {
  fit <- readRDS(fit_rds); out <- fit$out; gver <- fit$guidedPLS_version; gpath <- fit$guidedPLS_path; solver_used <- fit$solver
  stopifnot(gver == "1.3.1", solver_used == "qr"); fit_source <- "precomputed fit"
}
stopifnot(nrow(out$scoreX1) == nrow(X1), nrow(out$scoreX2) == nrow(X2), ncol(out$scoreX1) == ncol(out$scoreX2), length(out$res$d) == ncol(out$scoreX1))
lap("fit_s")

# --- select valid components, predict -------------------------------------------
d <- as.numeric(out$res$d); cols <- select_valid_components(d, tol = 1e-8)
res <- knn_label_transfer(out$scoreX1, out$scoreX2, rna$celltype, cols, k = k_nn)
lap("select_standardize_knn_s")
res_all <- knn_label_transfer(out$scoreX1, out$scoreX2, rna$celltype, seq_along(d), k = k_nn)     # check only (old behaviour)
t0 <- proc.time()[["elapsed"]]

# --- write --------------------------------------------------------------------
write.csv(data.frame(predicted_celltype = res$predicted, prediction_score = res$score), file.path(outdir, "predicted_labels.csv"), row.names = FALSE)
emb <- rbind(out$scoreX1[, cols, drop = FALSE], out$scoreX2[, cols, drop = FALSE]); colnames(emb) <- paste0("gPLS_", cols)
write.csv(data.frame(cell_id = c(rna$cell_id, atac$cell_id), modality = rep(c("RNA", "ATAC"), c(nrow(rna), nrow(atac))),
                     celltype = c(rna$celltype, atac$celltype), emb, check.names = FALSE), file.path(outdir, "embeddings.csv"), row.names = FALSE)
saveRDS(list(scoreX1 = out$scoreX1, scoreX2 = out$scoreX2, d = d, cols = cols, rna_cell_id = rna$cell_id, atac_cell_id = atac$cell_id, nn_idx = res$idx),
        file.path(outdir, "scores.rds"))
lap("write_s")
write.csv(data.frame(predicted_celltype = res_all$predicted, prediction_score = res_all$score), file.path(outdir, "predicted_labels_all_components.csv"), row.names = FALSE)
md5 <- function(x) { f <- tempfile(); writeLines(as.character(x), f); h <- unname(tools::md5sum(f)); unlink(f); h }
bl <- extSoftVersion()[["BLAS"]]
sel <- list(dataset_input = in_dir, guidedPLS_version = gver, guidedPLS_path = sub(normalizePath(getwd()), ".", gpath, fixed = TRUE), solver = solver_used, fit_source = fit_source,
  R_version = R.version.string, BLAS = basename(bl), threads = Sys.getenv("OMP_NUM_THREADS", "unset"),
  singular_values = d, rel_singular_values = d / d[1], rank_tol = 1e-8, n_components_returned = length(d), n_guide_categories = ncol(Y1),
  columns_used = cols, columns_dropped = setdiff(seq_along(d), cols), same_columns_both_modalities = TRUE,
  n_rna = nrow(rna), n_atac = nrow(atac), n_features_rna = ncol(X1), n_features_atac = ncol(X2),
  rna_cell_id_md5 = md5(rna$cell_id), atac_cell_id_md5 = md5(atac$cell_id), first_rna_cell_id = rna$cell_id[1], first_atac_cell_id = atac$cell_id[1],
  standardization = "per modality, per column: scale() (mean 0, sd 1) on all returned columns, then the used columns are taken",
  embedding_file = "raw (unstandardised) scores of the used columns, RNA rows then ATAC rows, metadata order",
  knn = list(k = k_nn, reference = "RNA", query = "ATAC", metric = "euclidean", search = "RANN::nn2 exact", vote = "majority, ties -> alphabetically first"),
  seed = "none (no random numbers used)",
  n_pred_changed_vs_all_components = sum(res$predicted != res_all$predicted),
  accuracy_celltype_valid = mean(res$predicted == atac$celltype), accuracy_celltype_all_components = mean(res_all$predicted == atac$celltype),
  timing_seconds = tm)
write_json(sel, file.path(outdir, "selection.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
write.csv(data.frame(stage = names(tm), seconds = unlist(tm)), file.path(outdir, "timing.csv"), row.names = FALSE)
cat(sprintf("guidedPLS %s (%s) solver=%s | kept %d of %d components (d/d1 = %s) | celltype accuracy %.4f (all components %.4f) | read %.1f s, fit %.2f s, select+kNN %.2f s, write %.2f s\n",
            gver, fit_source, solver_used, length(cols), length(d), paste(signif(d / d[1], 3), collapse = ", "),
            sel$accuracy_celltype_valid, sel$accuracy_celltype_all_components, tm$read_s, tm$fit_s, tm$select_standardize_knn_s, tm$write_s))
