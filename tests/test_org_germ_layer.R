# Tests of src/org_germ_layer.R (the R reader of the shared table). Usage: Rscript tests/test_org_germ_layer.R
source("src/org_germ_layer.R")
n_bad <- 0
ok <- function(name, cond) { cat(if (isTRUE(cond)) "PASS  " else "FAIL  ", name, "\n", sep = ""); if (!isTRUE(cond)) n_bad <<- n_bad + 1 }
err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
wr <- function(df) { f <- tempfile(fileext = ".tsv"); write.table(df, f, sep = "\t", quote = FALSE, row.names = FALSE); f }
T0 <- data.frame(celltype = c("Spinal cord", "Gut", "Somite"), germ_layer = c("Neuroectoderm", "Endoderm", "Mesoderm"), stringsAsFactors = FALSE)
m <- load_germ_layer_map(wr(T0))
ok("known answer", identical(map_germ_layer(c("Gut", "Somite", "Gut"), m), c("Endoderm", "Mesoderm", "Endoderm")))
f1 <- factor(c("Somite", "Gut", "Somite"), levels = c("Somite", "Gut")); f2 <- factor(c("Somite", "Gut", "Somite"), levels = c("Gut", "Somite"))
ok("factor input: same result for any level order", identical(map_germ_layer(f1, m), map_germ_layer(f2, m)) && identical(map_germ_layer(f1, m), c("Mesoderm", "Endoderm", "Mesoderm")))
ok("control: indexing the named vector by the factor (integer codes) gives a wrong answer", !identical(unname(m[f1]), c("Mesoderm", "Endoderm", "Mesoderm")))
ok("no partial matching ('Spinal cord (dorsal)' and 'Spinal' are errors)", err(map_germ_layer("Spinal cord (dorsal)", m)) && err(map_germ_layer("Spinal", m)))
ok("control: partial matching exists in R and would have matched", !is.null(as.list(m)$Spinal))
ok("missing label is an error", err(map_germ_layer(c("Gut", NA), m)))
ok("duplicated key is an error", err(load_germ_layer_map(wr(rbind(T0, data.frame(celltype = "Gut", germ_layer = "Mesoderm"))))))
ok("normalised collision is an error", err(load_germ_layer_map(wr(rbind(T0, data.frame(celltype = "gut", germ_layer = "Endoderm"))))))
ok("assignment outside the label system is an error", err(load_germ_layer_map(wr(rbind(T0, data.frame(celltype = "X", germ_layer = "Ectoderm"))))))
real <- load_germ_layer_map()
ok("the real table loads", length(real) > 0 && all(real %in% c(ORG_GERM_LAYER_CLASSES, "Unknown")))
if (n_bad) { cat(n_bad, "test(s) failed\n"); quit(status = 1) } else cat("all tests passed\n")
