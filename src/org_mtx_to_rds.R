# Fig. S6, Pamona: the two matrices given to guided-PLS (cells x features, Matrix Market) re-saved as sparse .rds
# for src/rev_linear_methods.R. Values and row / column order are unchanged; the matrices stay sparse.
# Usage: Rscript src/org_mtx_to_rds.R <X1.mtx> <X2.mtx> <outdir>
suppressPackageStartupMessages(library(Matrix))
a <- commandArgs(trailingOnly = TRUE); dir.create(a[3], recursive = TRUE, showWarnings = FALSE)
dims <- list()
for (k in 1:2) {
  X <- as(readMM(a[k]), "CsparseMatrix"); stopifnot(inherits(X, "sparseMatrix"), all(is.finite(X@x)))
  saveRDS(X, file.path(a[3], sprintf("X%d.rds", k))); dims[[k]] <- c(dim(X), length(X@x))
  cat(sprintf("X%d: %d cells x %d features, %d non-zero values (sparse)\n", k, nrow(X), ncol(X), length(X@x))); rm(X); invisible(gc())
}
write.csv(data.frame(matrix = c("X1", "X2"), source = a[1:2], n_cells = sapply(dims, `[`, 1), n_features = sapply(dims, `[`, 2), n_nonzero = sapply(dims, `[`, 3)),
          file.path(a[3], "matrix_dims.csv"), row.names = FALSE)
