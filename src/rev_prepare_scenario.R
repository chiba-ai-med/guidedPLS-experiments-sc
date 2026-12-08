# =============================================================================
# [Revision BIOINF-2026-2613] Scenario preparation
# =============================================================================
# Build one "scenario" (an RNA cell set + an ATAC cell set) from preprocessed
# Seurat objects. Feature extraction mirrors src/prepare_guide_labels.py:
#   X1 = log-normalised RNA, top-n HVG            (cells x genes,  sparse)
#   X2 = TF-IDF ATAC peaks, FindTopFeatures q75    (cells x peaks,  sparse)
#   G2 = log-normalised gene activity (if present) (cells x genes,  sparse)
# HVG / TF-IDF / top-peak selection are recomputed on the scenario's cells only
# (all unsupervised; no label is used here).
#
# Usage: Rscript src/rev_prepare_scenario.R key=value ...
#   rna_rds= atac_rds= outdir= label_map= [rna_cells= atac_cells=]
#   [n_hvg=3000] [extra_guides=colA,colB] [save_seurat=0|1] [save_gam=1|0]
# rna_cells / atac_cells: text file, one cell id per line (default: all cells)
# label_map: TSV with column `celltype` + one column per guide granularity.
# =============================================================================
suppressPackageStartupMessages({library(Seurat); library(Signac); library(Matrix)})

kv <- strsplit(commandArgs(trailingOnly = TRUE), "=", fixed = TRUE)
a  <- setNames(lapply(kv, function(x) paste(x[-1], collapse = "=")), sapply(kv, `[`, 1))
arg <- function(k, d = NULL) if (!is.null(a[[k]]) && nzchar(a[[k]])) a[[k]] else d
outdir <- arg("outdir"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
n_hvg  <- as.integer(arg("n_hvg", "3000"))

rna  <- readRDS(arg("rna_rds"))
atac <- readRDS(arg("atac_rds"))
if (!is.null(arg("rna_cells")))  rna  <- subset(rna,  cells = readLines(arg("rna_cells")))
if (!is.null(arg("atac_cells"))) atac <- subset(atac, cells = readLines(arg("atac_cells")))
if (inherits(rna[["RNA"]], "Assay5")) rna[["RNA"]] <- JoinLayers(rna[["RNA"]])
cat(sprintf("RNA cells: %d, ATAC cells: %d\n", ncol(rna), ncol(atac)))

# --- X1 ---
DefaultAssay(rna) <- "RNA"
rna <- NormalizeData(rna, verbose = FALSE)
rna <- FindVariableFeatures(rna, nfeatures = n_hvg, verbose = FALSE)
hvg <- VariableFeatures(rna)
x1  <- as(t(LayerData(rna, layer = "data")[hvg, ]), "CsparseMatrix")

# --- X2 ---
DefaultAssay(atac) <- "ATAC"
atac <- RunTFIDF(atac, verbose = FALSE)
atac <- FindTopFeatures(atac, min.cutoff = "q75", verbose = FALSE)
top  <- VariableFeatures(atac)
x2   <- as(t(LayerData(atac, layer = "data")[top, ]), "CsparseMatrix")
cat(sprintf("X1: %d x %d, X2: %d x %d\n", nrow(x1), ncol(x1), nrow(x2), ncol(x2)))
saveRDS(x1, file.path(outdir, "X1.rds"))
saveRDS(x2, file.path(outdir, "X2.rds"))

# --- G2 (gene activity; only used by feature-linked methods) ---
if ("GAM" %in% Assays(atac) && arg("save_gam", "1") == "1") {
  DefaultAssay(atac) <- "GAM"
  if (inherits(atac[["GAM"]], "Assay5")) atac[["GAM"]] <- JoinLayers(atac[["GAM"]])
  atac <- NormalizeData(atac, verbose = FALSE)
  g2 <- as(t(LayerData(atac, layer = "data")), "CsparseMatrix")
  saveRDS(g2, file.path(outdir, "G2.rds"))
  cat(sprintf("G2: %d x %d\n", nrow(g2), ncol(g2)))
}

# --- metadata + guide columns ---
map <- read.delim(arg("label_map"), stringsAsFactors = FALSE, check.names = FALSE)
extra <- if (is.null(arg("extra_guides"))) character(0) else strsplit(arg("extra_guides"), ",")[[1]]
mk_meta <- function(obj) {
  md <- obj@meta.data
  out <- data.frame(cell_id = colnames(obj), celltype = as.character(md$celltype),
                    stringsAsFactors = FALSE)
  for (cn in c("paired_barcode", "donor", "batch", "site"))
    if (cn %in% colnames(md)) out[[cn]] <- as.character(md[[cn]])
  stopifnot(all(out$celltype %in% map$celltype))
  for (g in setdiff(colnames(map), "celltype"))
    out[[paste0("guide_", g)]] <- map[[g]][match(out$celltype, map$celltype)]
  out$guide_celltype <- out$celltype              # oracle guide (= evaluation label)
  for (g in extra) out[[paste0("guide_", g)]] <- paste0(g, as.character(md[[g]]))
  out
}
write.csv(mk_meta(rna),  file.path(outdir, "rna_meta.csv"),  row.names = FALSE)
write.csv(mk_meta(atac), file.path(outdir, "atac_meta.csv"), row.names = FALSE)

# --- Seurat objects for the existing GAM-based baseline scripts ---
if (arg("save_seurat", "0") == "1") {
  saveRDS(rna, file.path(outdir, "rna.rds"))
  DefaultAssay(atac) <- "GAM"; atac[["ATAC"]] <- NULL
  saveRDS(atac, file.path(outdir, "atac.rds"))
}
cat("Done.\n")
