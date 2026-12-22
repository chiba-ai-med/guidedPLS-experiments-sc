# Known-answer tests for src/final_rank_utils.R. Run: Rscript tests/test_final_rank.R
# Each test would fail for a plausible wrong implementation (all columns used,
# count assumed = categories - 1, row IDs not checked).
suppressPackageStartupMessages(library(RANN))
source("src/final_rank_utils.R")
ok <- function(name, expr) { r <- tryCatch(isTRUE(expr), error = function(e) FALSE); cat(sprintf("%-78s %s\n", name, if (r) "PASS" else "FAIL")); if (!r) quit(status = 1) }
fails <- function(expr) inherits(tryCatch(expr, error = function(e) e), "error")

# --- 1. selection rule -------------------------------------------------------
ok("keeps components with d_i/d_1 > 1e-8", identical(select_valid_components(c(10, 3, 1e-3, 5e-11)), 1:3))
ok("two null components (not 'categories - 1')", identical(select_valid_components(c(5, 2, 1e-20, 1e-27)), 1:2))
ok("no null component: all kept", identical(select_valid_components(c(5, 2, 1)), 1:3))
ok("boundary: ratio exactly 1e-8 is dropped", identical(select_valid_components(c(1, 1e-8)), 1L))
ok("leading singular value 0 is an error", fails(select_valid_components(c(0, 0))))
ok("non-finite singular value is an error", fails(select_valid_components(c(3, NaN))) && fails(select_valid_components(c(Inf, 1))))
ok("unsorted singular values are an error", fails(select_valid_components(c(1, 2))))
# --- 2. row IDs --------------------------------------------------------------
ids <- paste0("c", 1:6)
ok("identical IDs pass", check_row_ids(ids, ids))
ok("swapped rows are detected", fails(check_row_ids(ids[c(2, 1, 3:6)], ids)))
ok("different length is detected", fails(check_row_ids(ids[-1], ids)))
ok("duplicated IDs are detected", fails(check_row_ids(c(ids[1], ids[1], ids[3:6]), c(ids[1], ids[1], ids[3:6]))))
# --- 3. known answer: two classes separated on components 1 and 2 ------------
set.seed(1)
n <- 60; lab <- rep(c("A", "B"), each = n / 2)
ref <- cbind(c(rnorm(n / 2, -5), rnorm(n / 2, 5)), c(rnorm(n / 2, 4), rnorm(n / 2, -4)), rnorm(n))          # col 3 = "null" direction
qry <- cbind(c(rnorm(n / 2, -5), rnorm(n / 2, 5)), c(rnorm(n / 2, 4), rnorm(n / 2, -4)), rnorm(n))
d <- c(100, 1, 1e-12)
cols <- select_valid_components(d)
p0 <- knn_label_transfer(ref, qry, lab, cols, k = 11)
ok("known answer: every query cell gets its class", identical(unname(p0$predicted), lab))
ok("known answer: confidence is 1", all(p0$score == 1))
# --- 4. the null column must not matter --------------------------------------
ref2 <- ref; qry2 <- qry
ref2[, 3] <- rnorm(n, sd = 1e3) + rep(c(900, -900), each = n / 2)      # large, and anti-correlated with the class
qry2[, 3] <- rnorm(n, sd = 1e3) + rep(c(-900, 900), each = n / 2)
p1 <- knn_label_transfer(ref2, qry2, lab, cols, k = 11)
ok("changing only the null column: same used columns", identical(p0$cols, p1$cols))
ok("changing only the null column: same neighbours", identical(p0$idx, p1$idx))
ok("changing only the null column: same predictions", identical(p0$predicted, p1$predicted))
# an implementation that uses all columns is detected by the same perturbation
pa0 <- knn_label_transfer(ref, qry, lab, 1:3, k = 11); pa1 <- knn_label_transfer(ref2, qry2, lab, 1:3, k = 11)
ok("all-column version changes its neighbours under that perturbation (detectable)", !identical(pa0$idx, pa1$idx))
# one valid + one null component: the all-column version gets the labels wrong, the valid-column version does not
r1 <- cbind(ref[, 1], rep(c(50, -50), each = n / 2) + rnorm(n)); q1 <- cbind(qry[, 1], rep(c(-50, 50), each = n / 2) + rnorm(n) * 0.01)
c1 <- select_valid_components(c(100, 1e-12))
ok("1 valid + 1 null: valid-column version is correct", identical(unname(knn_label_transfer(r1, q1, lab, c1)$predicted), lab))
ok("1 valid + 1 null: all-column version differs from it", !identical(unname(knn_label_transfer(r1, q1, lab, 1:2)$predicted), lab) || !identical(knn_label_transfer(r1, q1, lab, 1:2)$idx, knn_label_transfer(r1, q1, lab, c1)$idx))
# --- 5. the same columns are used in both modalities; row order matters ------
ok("different column counts in the two modalities are an error", fails(knn_label_transfer(ref, qry[, 1:2], lab, cols)))
ok("a column index outside the matrix is an error", fails(knn_label_transfer(ref, qry, lab, c(1, 4))))
perm <- c(n:1)
pp <- knn_label_transfer(ref[perm, ], qry, lab, cols, k = 11)          # reference rows swapped, labels not
ok("swapping reference rows without their labels changes predictions (ID check is needed)", mean(pp$predicted == lab) < 0.1)
# --- 6. standardisation is per modality and per column -----------------------
z <- standardize_scores(ref)
ok("standardised columns have mean 0 and sd 1", all(abs(colMeans(z)) < 1e-12) && all(abs(apply(z, 2, sd) - 1) < 1e-12))
ok("a constant used column is an error (non-finite after scaling)", fails(knn_label_transfer(cbind(ref[, 1], 1), cbind(qry[, 1], 1), lab, 1:2)))
cat("all tests passed\n")
