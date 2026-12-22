# =============================================================================
# guided-PLS 実行 + kNNWarping によるラベル転送
# =============================================================================
# Usage: Rscript src/run_guidedpls.R \
#   <X1.csv> <X2.csv> <Y1.csv> <Y2.csv> \
#   <rna_metadata.csv> \
#   <out_labels.csv> <out_rdata> \
#   <r> <k>
# =============================================================================

suppressPackageStartupMessages({
  library(RANN)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
x1_file       <- args[1]
x2_file       <- args[2]
y1_file       <- args[3]
y2_file       <- args[4]
rna_meta_file <- args[5]
out_labels    <- args[6]
out_rdata     <- args[7]
r_dim         <- as.integer(args[8])
k_nn          <- as.integer(args[9])
# Optional 10th argument (guidedPLS 1.3.1 re-computation): an .rds written by
# src/v131_main_fit.R holding a guidedPLS() result fitted elsewhere (container with
# guidedPLS 1.3.1, solver = "qr"). Without it the script behaves exactly as before.
fit_rds       <- if (length(args) >= 10) args[10] else NA

cat("=== guided-PLS execution ===\n")
if (is.na(fit_rds)) {
  suppressPackageStartupMessages(library(guidedPLS))
  cat(sprintf("guidedPLS version: %s\n", as.character(packageVersion("guidedPLS"))))
} else {
  fit <- readRDS(fit_rds)
  cat(sprintf("guidedPLS version: %s (precomputed fit, solver = %s, %s)\n", fit$guidedPLS_version, fit$solver, fit_rds))
}

# --- 1. データ読み込み (X1, X2 は sparse, guidedPLS v1.2.0+ がそのまま受理) ---
cat("Loading data ...\n")
X1 <- readMM(x1_file)   # cells x features, sparse
X2 <- readMM(x2_file)
if (!inherits(X1, "CsparseMatrix")) X1 <- as(X1, "CsparseMatrix")
if (!inherits(X2, "CsparseMatrix")) X2 <- as(X2, "CsparseMatrix")
Y1 <- as.matrix(read.csv(y1_file, header = TRUE))
Y2 <- as.matrix(read.csv(y2_file, header = TRUE))

rna_meta <- read.csv(rna_meta_file, stringsAsFactors = FALSE)

cat(sprintf("X1: %d x %d (RNA)\n", nrow(X1), ncol(X1)))
cat(sprintf("X2: %d x %d (ATAC)\n", nrow(X2), ncol(X2)))
cat(sprintf("Y1: %d x %d\n", nrow(Y1), ncol(Y1)))
cat(sprintf("Y2: %d x %d\n", nrow(Y2), ncol(Y2)))

# --- 2. guided-PLS 実行 ---
if (is.na(fit_rds)) {
cat("Running guidedPLS ...\n")
out <- guidedPLS(
  X1 = X1,
  X2 = X2,
  Y1 = Y1,
  Y2 = Y2,
  cortest = FALSE,
  verbose = TRUE
)
} else {
  out <- fit$out
  stopifnot(nrow(out$scoreX1) == nrow(X1), nrow(out$scoreX2) == nrow(X2),
            nrow(out$loadingYX1) == ncol(X1), nrow(out$loadingYX2) == ncol(X2))
}

# --- 3. kNNWarping ---
cat("Running kNNWarping ...\n")

# スコアの標準化
scoreX1 <- apply(out$scoreX1, 2, scale)
scoreX2 <- apply(out$scoreX2, 2, scale)

# 利用可能な次元数の調整
r_use <- min(r_dim, ncol(scoreX1), ncol(scoreX2))
cat(sprintf("Using r = %d PLS dimensions\n", r_use))

# ターゲット(ATAC)各細胞に対し、ソース(RNA)潜在空間でk近傍を探索
nn <- RANN::nn2(
  data  = scoreX1[, seq(r_use)],
  query = scoreX2[, seq(r_use)],
  k = k_nn
)
idx <- nn$nn.idx

# --- 4. ラベル転送 (RNA celltype → ATAC) ---
cat("Transferring labels ...\n")

# RNA細胞のcelltype
rna_celltype <- rna_meta$celltype

# 各ATAC細胞について、k近傍RNA細胞のcelltypeの多数決
predicted_celltype <- apply(idx, 1, function(idxs) {
  neighbor_types <- rna_celltype[idxs]
  tab <- table(neighbor_types)
  names(tab)[which.max(tab)]
})

# 予測確信度 (多数決の割合)
prediction_score <- apply(idx, 1, function(idxs) {
  neighbor_types <- rna_celltype[idxs]
  tab <- table(neighbor_types)
  max(tab) / sum(tab)
})

# --- 5. 保存 ---
result <- data.frame(
  predicted_celltype = predicted_celltype,
  prediction_score   = prediction_score,
  stringsAsFactors   = FALSE
)
write.csv(result, out_labels, row.names = FALSE)

save(out, nn, idx, file = out_rdata)

cat(sprintf("Predicted labels saved: %d cells\n", nrow(result)))
cat("Prediction distribution:\n")
print(table(predicted_celltype))
cat("Done.\n")
