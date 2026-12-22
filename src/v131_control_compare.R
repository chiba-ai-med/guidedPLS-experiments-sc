# =============================================================================
# [guidedPLS 1.3.1 re-computation] compare the two control files written by
# src/v131_control.R (old 1.2.0 process vs 1.3.1 process), stage by stage:
# input -> aggregation -> singular values -> loadings / scores -> post-processing -> prediction
# =============================================================================
# Usage: Rscript src/v131_control_compare.R <old.rds> <new.rds> <label> <out.csv>
# Signs are aligned per component with ONE sign for both modalities; numerically null
# components (d_i / d_1 <= 1e-8) are compared as subspaces only. Alignment is diagnostic;
# predictions are computed from the unaligned outputs.
# =============================================================================
suppressPackageStartupMessages(library(RANN))
args <- commandArgs(trailingOnly = TRUE)
o <- readRDS(args[1]); n <- readRDS(args[2]); label <- args[3]; outf <- args[4]
rows <- list()
add <- function(stage, pair, a, b, note = "") {
  a <- as.matrix(a); b <- as.matrix(b)
  tol <- 1e-10 + 1e-8 * pmax(abs(a), abs(b))
  rows[[length(rows) + 1]] <<- data.frame(control = label, stage = stage, pair = pair, identical = identical(unname(a), unname(b)),
    max_abs_diff = max(abs(a - b)), rel_frobenius = sqrt(sum((a - b)^2)) / max(sqrt(sum(b^2)), .Machine$double.xmin),
    within_tol = all(abs(a - b) <= tol), note = note, stringsAsFactors = FALSE)
}
sc <- function(Z) { Z <- apply(Z, 2, scale); Z[!is.finite(Z)] <- 0; Z }
pred <- function(zr, zq, lab, k = 11) {              # run_guidedpls.R voting rule
  idx <- RANN::nn2(zr, zq, k = min(k, nrow(zr)))$nn.idx
  apply(idx, 1, function(i) { tab <- table(lab[i]); names(tab)[which.max(tab)] })
}
stopifnot(identical(o$idx1, n$idx1), identical(o$idx2, n$idx2), identical(o$levels, n$levels))
add("1 input", "old vs new process", o$input_digest, n$input_digest)
add("2 aggregation YX1", "1.2.0 vs 1.3.1", o$YX1, n$YX1); add("2 aggregation YX2", "1.2.0 vs 1.3.1", o$YX2, n$YX2)

cmp_gpls <- function(A, B, pair) {
  nn <- which(A$d > 1e-8 * A$d[1]); nul <- setdiff(seq_along(A$d), nn)
  add("3 singular values (non-null)", pair, A$d[nn], B$d[nn],
      sprintf("non-null %d of %d; null d: %s vs %s", length(nn), length(A$d), paste(signif(A$d[nul], 3), collapse = ","), paste(signif(B$d[nul], 3), collapse = ",")))
  sg <- sign(colSums(A$u * B$u) + colSums(A$v * B$v)); sg[sg == 0] <- 1
  gap <- if (length(nn) > 1) min(abs(diff(A$d[nn])) / A$d[1]) else NA
  add("4 loading RNA (non-null, sign-aligned)", pair, A$u[, nn], sweep(B$u[, nn, drop = FALSE], 2, sg[nn], "*"), sprintf("signs flipped: %d; min relative gap %.3g", sum(sg[nn] < 0), gap))
  add("4 loading ATAC (non-null, sign-aligned)", pair, A$v[, nn], sweep(B$v[, nn, drop = FALSE], 2, sg[nn], "*"))
  add("4 score RNA (non-null, sign-aligned)", pair, A$s1[, nn], sweep(B$s1[, nn, drop = FALSE], 2, sg[nn], "*"))
  add("4 score ATAC (non-null, sign-aligned)", pair, A$s2[, nn], sweep(B$s2[, nn, drop = FALSE], 2, sg[nn], "*"))
  if (length(nul)) {
    add("4 loading RNA (null comps, sign-aligned)", pair, A$u[, nul], sweep(B$u[, nul, drop = FALSE], 2, sg[nul], "*"),
        sprintf("|cos| RNA %s, ATAC %s", paste(signif(abs(colSums(A$u[, nul, drop = FALSE] * B$u[, nul, drop = FALSE])), 3), collapse = ","),
                paste(signif(abs(colSums(A$v[, nul, drop = FALSE] * B$v[, nul, drop = FALSE])), 3), collapse = ",")))
  }
  add("5 z-scored scores RNA (non-null, sign-aligned)", pair, sc(A$s1[, nn, drop = FALSE]), sweep(sc(B$s1[, nn, drop = FALSE]), 2, sg[nn], "*"))
  for (v in c("all", "nonnull")) {
    cols <- if (v == "all") seq_along(A$d) else nn
    pa <- pred(sc(A$s1)[, cols, drop = FALSE], sc(A$s2)[, cols, drop = FALSE], o$celltype1)
    pb <- pred(sc(B$s1)[, cols, drop = FALSE], sc(B$s2)[, cols, drop = FALSE], o$celltype1)
    rows[[length(rows) + 1]] <<- data.frame(control = label, stage = sprintf("6 prediction RNA->ATAC, z-scored, %s comps", v), pair = pair,
      identical = identical(pa, pb), max_abs_diff = sum(pa != pb), rel_frobenius = mean(pa != pb), within_tol = all(pa == pb),
      note = sprintf("n mismatched labels / rate; acc %.4f vs %.4f", mean(pa == o$celltype2), mean(pb == o$celltype2)), stringsAsFactors = FALSE)
  }
}
cmp_gpls(o$gpls_old, n$gpls_svd, "1.2.0 guidedPLS vs 1.3.1 svd")
cmp_gpls(o$gpls_old, n$gpls_qr,  "1.2.0 guidedPLS vs 1.3.1 qr")
cmp_gpls(n$gpls_svd, n$gpls_qr,  "1.3.1 svd vs 1.3.1 qr")

for (p in c("unit", "ls")) {
  A <- o[[paste0("agg_", p, "_old")]]; B <- n[[paste0("agg_", p, "_new")]]; pair <- sprintf("old local aggpca vs aggrPCA(proj=%s)", p)
  add("2 aggregation: category-mean centre mu1/mu2", pair, c(A$mu1, A$mu2), c(B$mu1, B$mu2))
  add("2 aggregation: block norms b1/b2", pair, c(A$b1, A$b2), c(B$b1, B$b2))
  add("3 singular values (first k)", pair, A$d[seq_len(A$k)], B$d[seq_len(B$k)],
      sprintf("k old %d, k used %d, package auto k %d, package rank %d; trailing d %s vs %s", A$k, B$k, B$k_auto, B$rank,
              paste(signif(A$d[-seq_len(A$k)], 3), collapse = ","), paste(signif(B$d[-seq_len(B$k)], 3), collapse = ",")))
  sg <- sign(colSums(A$L1 * B$L1) + colSums(A$L2 * B$L2)); sg[sg == 0] <- 1
  add("4 loading L1 (sign-aligned)", pair, A$L1, sweep(B$L1, 2, sg, "*"), sprintf("signs flipped: %d", sum(sg < 0)))
  add("4 loading L2 (sign-aligned)", pair, A$L2, sweep(B$L2, 2, sg, "*"))
  add("4 score RNA (sign-aligned)", pair, A$s1, sweep(B$s1, 2, sg, "*")); add("4 score ATAC (sign-aligned)", pair, A$s2, sweep(B$s2, 2, sg, "*"))
  for (z in c("raw", "z")) {
    f <- if (z == "z") sc else identity
    pa <- pred(f(A$s1), f(A$s2), o$celltype1); pb <- pred(f(B$s1), f(B$s2), o$celltype1)
    rows[[length(rows) + 1]] <- data.frame(control = label, stage = sprintf("6 prediction RNA->ATAC, %s scores", z), pair = pair,
      identical = identical(pa, pb), max_abs_diff = sum(pa != pb), rel_frobenius = mean(pa != pb), within_tol = all(pa == pb),
      note = sprintf("n mismatched labels / rate; acc %.4f vs %.4f", mean(pa == o$celltype2), mean(pb == o$celltype2)), stringsAsFactors = FALSE)
  }
}
out <- do.call(rbind, rows); write.csv(out, outf, row.names = FALSE)
print(out[, c("stage", "pair", "identical", "max_abs_diff", "rel_frobenius", "within_tol")], row.names = FALSE, digits = 3)
