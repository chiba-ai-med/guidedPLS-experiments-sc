# =============================================================================
# [Final revision, guidedPLS 1.3.1] shared helpers: which guided-PLS components
# are used, and the label transfer on exactly those components.
# Rule (same as src/rev_truncate_rank.py / workflow/v131.smk): keep component i
# iff d_i / d_1 > tol (tol = 1e-8). The number kept is measured, never assumed
# to be "categories - 1".
# Standardisation and kNN voting are the code of src/run_guidedpls.R
# (per-modality, per-column scale(); RANN::nn2, Euclidean, exact; majority vote,
# ties -> first level of table(), i.e. alphabetical).
# =============================================================================
select_valid_components <- function(d, tol = 1e-8) {
  d <- as.numeric(d)
  if (length(d) == 0) stop("no singular values")
  if (any(!is.finite(d))) stop("non-finite singular value")
  if (d[1] <= 0) stop("leading singular value is not positive")
  if (any(diff(d) > 0)) stop("singular values are not in decreasing order")
  which(d / d[1] > tol)
}
check_row_ids <- function(ids_scores, ids_meta, what = "cells") {
  if (is.null(ids_scores) || is.null(ids_meta)) stop(sprintf("%s: missing row IDs", what))
  if (length(ids_scores) != length(ids_meta)) stop(sprintf("%s: %d score rows vs %d metadata rows", what, length(ids_scores), length(ids_meta)))
  if (anyDuplicated(ids_meta)) stop(sprintf("%s: duplicated IDs", what))
  if (!identical(as.character(ids_scores), as.character(ids_meta))) stop(sprintf("%s: row ID order differs between scores and metadata", what))
  invisible(TRUE)
}
standardize_scores <- function(s) { z <- apply(s, 2, scale); dimnames(z) <- dimnames(s); z }
# reference = RNA (labels known), query = ATAC. `cols` are the columns used in BOTH modalities.
knn_label_transfer <- function(score_ref, score_query, ref_labels, cols, k = 11) {
  stopifnot(ncol(score_ref) == ncol(score_query), length(ref_labels) == nrow(score_ref),
            length(cols) >= 1, all(cols %in% seq_len(ncol(score_ref))), !anyDuplicated(cols))
  z1 <- standardize_scores(score_ref)[, cols, drop = FALSE]; z2 <- standardize_scores(score_query)[, cols, drop = FALSE]
  if (any(!is.finite(z1)) || any(!is.finite(z2))) stop("non-finite standardised score in a used column")
  nn <- RANN::nn2(data = z1, query = z2, k = k)
  pred <- apply(nn$nn.idx, 1, function(i) { tab <- table(ref_labels[i]); names(tab)[which.max(tab)] })
  conf <- apply(nn$nn.idx, 1, function(i) { tab <- table(ref_labels[i]); max(tab) / sum(tab) })
  list(predicted = pred, score = conf, idx = nn$nn.idx, cols = cols)
}
