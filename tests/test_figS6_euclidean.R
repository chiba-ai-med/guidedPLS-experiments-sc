# Tests for src/figS6_euclidean.R (small data only). Run: Rscript tests/test_figS6_euclidean.R
suppressPackageStartupMessages(library(uwot))
source("src/figS6_euclidean.R")          # defines functions only (the main block runs only when the script itself is executed)
ok <- function(name, cond) { if (!isTRUE(cond)) stop("FAILED: ", name); cat("ok  ", name, "\n") }

# 1. Vectors with the same direction and different lengths: cosine distance 0, Euclidean distance > 0.
set.seed(1); ang <- runif(40, 0, 2 * pi); u <- cbind(cos(ang), sin(ang)); X <- rbind(u, 3 * u)          # row i and row i + 40 share a direction
cosd <- function(a, b) 1 - sum(a * b) / sqrt(sum(a^2) * sum(b^2))
ok("cosine distance of v and 3v is 0", all(abs(sapply(1:40, function(i) cosd(X[i, ], X[i + 40, ]))) < 1e-12))
ok("Euclidean distance of v and 3v is positive", all(sqrt(rowSums((X[1:40, ] - X[41:80, ])^2)) > 1.99))
# the same through uwot's own neighbour search (the distance UMAP actually uses)
nn_c <- uwot::umap(X, n_neighbors = 2, metric = "cosine", ret_nn = TRUE, n_epochs = 1, n_threads = 1)$nn$cosine
nn_e <- uwot::umap(X, n_neighbors = 2, metric = "euclidean", ret_nn = TRUE, n_epochs = 1, n_threads = 1)$nn$euclidean
ok("uwot cosine: nearest neighbour at distance 0 for every point", all(abs(nn_c$dist[, 2]) < 1e-6))
ok("uwot Euclidean: nearest neighbour at positive distance for every point", all(nn_e$dist[, 2] > 1e-3))

# 2. An old coordinate file with the same cell IDs does not short-cut the Euclidean computation.
td <- tempfile("s6e"); dir.create(td); set.seed(2); n <- 300
emb <- data.frame(cell_id = sprintf("c%03d", 1:n), modality = rep(c("RNA", "ATAC"), each = n / 2), celltype = "x", gPLS_1 = rnorm(n), gPLS_2 = rnorm(n))
ef <- file.path(td, "embeddings.csv"); write.csv(emb, ef, row.names = FALSE)
old <- data.frame(method = "gPLS", cell_id = emb$cell_id, UMAP1 = 999, UMAP2 = -999)                  # sentinel "cache", same IDs, in the output directory
write.csv(old, file.path(td, "figS6_umap_coords.csv"), row.names = FALSE)
old_md5 <- tools::md5sum(file.path(td, "figS6_umap_coords.csv"))
out <- file.path(td, "figS6_umap_coords_euclidean.csv"); log <- file.path(td, "calls.log")
res <- s6e_compute(c(gPLS = ef), out, "euclidean", log)
ok("new coordinates are computed (not the sentinel values)", nrow(res) == n && !any(res$UMAP1 == 999) && !any(res$UMAP2 == -999) && all(is.finite(res$UMAP1)))
ok("the call is logged as a new Euclidean run", length(l <- readLines(log)) == 1 && grepl("metric = \"euclidean\"", l) && grepl("new run", l) && grepl("300 x 2", l, fixed = TRUE))
ok("the old file is left as it was", identical(unname(tools::md5sum(file.path(td, "figS6_umap_coords.csv"))), unname(old_md5)))
ok("writing to the name of the cosine control is refused", inherits(try(s6e_compute(c(gPLS = ef), file.path(td, "figS6_umap_coords.csv"), "euclidean"), silent = TRUE), "try-error"))
res2 <- s6e_compute(c(gPLS = ef), out, "euclidean"); ok("same seed, same result", isTRUE(all.equal(res, res2)))
cs <- s6e_compute(c(gPLS = ef), file.path(td, "cos.csv"), "cosine"); ok("cosine and Euclidean give different coordinates", !isTRUE(all.equal(cs$UMAP1, res$UMAP1)))

# 3. Only the label columns are dropped; the numeric matrix is passed unchanged.
r <- s6e_read_embedding(ef); ok("matrix = numeric columns as they are", identical(r$cols, c("gPLS_1", "gPLS_2")) && isTRUE(all.equal(unname(r$emb), unname(as.matrix(emb[, 4:5])), tolerance = 1e-12)))   # CSV keeps 15 significant digits
dup <- emb; dup$cell_id[2] <- dup$cell_id[1]; df <- file.path(td, "dup.csv"); write.csv(dup, df, row.names = FALSE)
ok("duplicated cell IDs are an error", inherits(try(s6e_read_embedding(df), silent = TRUE), "try-error"))

# 4. Coordinates are matched by cell ID, not by position.
sh <- res[sample(n), ]; k <- s6e_by_id(sh, "gPLS", emb$cell_id); ok("matching by ID restores the order", identical(k$UMAP1, res$UMAP1))
ok("a missing cell is an error", inherits(try(s6e_by_id(sh[-1, ], "gPLS", emb$cell_id), silent = TRUE), "try-error"))
cat("all tests passed\n")
