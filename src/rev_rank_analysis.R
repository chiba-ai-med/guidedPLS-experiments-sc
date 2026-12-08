# =============================================================================
# [Revision BIOINF-2026-2613] Rank / spectrum of the metadata-guided matrix
# =============================================================================
# For one (scenario, guide): class-size distribution, singular values of
# M = (Y1'X1)'(Y2'X2) as defined in guidedPLS (norm = sum) and for the two
# class-size-normalised VARIANTS (mean, sqrt), numerical rank (d_i/d_1 > 1e-8),
# effective rank exp(H(p)), p_i = d_i / sum(d), and split-half reproducibility:
# cells of each modality are split at random into two halves (seeded, stratified
# by nothing), the decomposition is refitted on each half pair and |cosine|
# between matched loading vectors is reported per component.
# A component is called "informative" if it is numerically non-null AND
# min(|cos_u|, |cos_v|) >= 0.5 (a working definition, stated in the report).
# Usage: Rscript src/rev_rank_analysis.R <scenario_dir> <guide> <out_csv> <seed>
# =============================================================================
suppressPackageStartupMessages({library(Matrix)})
args <- commandArgs(trailingOnly = TRUE)
sdir <- args[1]; guide <- args[2]; out_csv <- args[3]; seed <- as.integer(args[4])
set.seed(seed)
X1 <- readRDS(file.path(sdir, "X1.rds")); X2 <- readRDS(file.path(sdir, "X2.rds"))
m1 <- read.csv(file.path(sdir, "rna_meta.csv"), check.names = FALSE, stringsAsFactors = FALSE)
m2 <- read.csv(file.path(sdir, "atac_meta.csv"), check.names = FALSE, stringsAsFactors = FALSE)
l1 <- as.character(m1[[paste0("guide_", guide)]]); l2 <- as.character(m2[[paste0("guide_", guide)]])
lev <- sort(union(l1, l2))
onehot <- function(l) { Y <- matrix(0, length(l), length(lev)); Y[cbind(seq_along(l), match(l, lev))] <- 1; Y }
class_agg <- function(X, Y, norm) {
  mu <- Matrix::rowMeans(X); s <- sqrt(pmax((Matrix::rowSums(X^2) - ncol(X) * mu^2) / (ncol(X) - 1), 0))
  Yw <- Y / s; S <- as.matrix(crossprod(Yw, X)) - as.vector(crossprod(Yw, mu)); n <- colSums(Y)
  if (norm == "mean") S <- S / pmax(n, 1); if (norm == "sqrt") S <- S / sqrt(pmax(n, 1))
  S <- scale(S); S[!is.finite(S)] <- 0; S }
svd_cross <- function(A, B) { qa <- qr(t(A)); qb <- qr(t(B)); s <- svd(qr.R(qa) %*% t(qr.R(qb)))
  list(u = qr.Q(qa) %*% s$u, v = qr.Q(qb) %*% s$v, d = s$d) }
fit <- function(i1, i2, norm) svd_cross(class_agg(X1[i1, , drop = FALSE], onehot(l1[i1]), norm),
                                        class_agg(X2[i2, , drop = FALSE], onehot(l2[i2]), norm))
h1 <- sample(nrow(X1)) <= nrow(X1) / 2; h2 <- sample(nrow(X2)) <= nrow(X2) / 2
n1 <- table(factor(l1, lev)); n2 <- table(factor(l2, lev))
ent <- function(n) { p <- n[n > 0] / sum(n); -sum(p * log(p)) / log(length(lev)) }
rows <- list()
for (norm in c("sum", "mean", "sqrt")) {
  f <- fit(seq_len(nrow(X1)), seq_len(nrow(X2)), norm)
  fa <- fit(which(h1), which(h2), norm); fb <- fit(which(!h1), which(!h2), norm)
  d <- f$d; p <- d / sum(d); p <- p[p > 0]
  rows[[norm]] <- data.frame(
    scenario = basename(sdir), guide = guide, class_norm = norm, component = seq_along(d),
    n_categories = length(lev), singular_value = d, rel_singular_value = d / d[1],
    numerical_rank = sum(d / d[1] > 1e-8), effective_rank = exp(-sum(p * log(p))),
    splithalf_cos_u = abs(colSums(fa$u * fb$u)), splithalf_cos_v = abs(colSums(fa$v * fb$v)),
    class_min_rna = min(n1), class_median_rna = median(n1), class_max_rna = max(n1),
    class_min_atac = min(n2), class_max_atac = max(n2),
    imbalance_ratio_rna = max(n1) / max(min(n1), 1), norm_entropy_rna = ent(n1), norm_entropy_atac = ent(n2),
    class_sizes_rna = paste(sprintf("%s=%d", lev, as.integer(n1)), collapse = ";"),
    class_sizes_atac = paste(sprintf("%s=%d", lev, as.integer(n2)), collapse = ";"))
  rows[[norm]]$informative <- with(rows[[norm]], rel_singular_value > 1e-8 &
                                   pmin(splithalf_cos_u, splithalf_cos_v) >= 0.5)
  rows[[norm]]$n_informative <- sum(rows[[norm]]$informative)
}
dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, rows), out_csv, row.names = FALSE)
cat("Done.\n")
