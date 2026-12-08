# =============================================================================
# [Revision BIOINF-2026-2613] BMMC per-batch matrices -> Seurat objects
# =============================================================================
# Usage: Rscript src/rev_build_bmmc_seurat.R <indir> <out_rna.rds> <out_atac.rds> <out_cells_prefix>
# RNA / ATAC cells get `_R` / `_A` suffixes (as in preprocess_pbmc.R) so that the
# pairing is invisible to every method; `paired_barcode` keeps the original id.
# The ATAC object carries a plain "ATAC" peak-count assay (no fragment file is
# needed for TF-IDF) and a "GAM" assay built from the authors' gene activity
# (log-normalised; back-transformed with expm1 so that the existing baseline
# scripts can re-normalise it like a count matrix).
# Cell lists written: <prefix>_S1_R.txt, <prefix>_S1_A.txt, <prefix>_S2_A.txt
# =============================================================================
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
options(Seurat.object.assay.version = "v3")
args <- commandArgs(trailingOnly = TRUE)
indir <- args[1]; out_rna <- args[2]; out_atac <- args[3]; prefix <- args[4]

obs <- read.csv(file.path(indir, "obs.csv"), stringsAsFactors = FALSE)
rd <- function(f, rn) { m <- as(readMM(file.path(indir, f)), "CsparseMatrix")
  rownames(m) <- make.unique(readLines(file.path(indir, rn))); m }
rna_c <- rd("rna_counts.mtx", "genes.txt")
atac_c <- rd("atac_counts.mtx", "peaks.txt")
gam <- rd("gam.mtx", "gam_genes.txt"); gam@x <- expm1(gam@x)
md <- data.frame(celltype = obs$celltype, donor = obs$donor, batch = obs$batch,
                 site = obs$site, paired_barcode = obs$barcode, set = obs$set,
                 stringsAsFactors = FALSE)

colnames(rna_c) <- paste0(obs$barcode, "_R")
rna <- CreateSeuratObject(counts = rna_c, assay = "RNA",
                          meta.data = `rownames<-`(md, colnames(rna_c)))
saveRDS(rna, out_rna)

colnames(atac_c) <- colnames(gam) <- paste0(obs$barcode, "_A")
atac <- CreateSeuratObject(counts = atac_c, assay = "ATAC",
                           meta.data = `rownames<-`(md, colnames(atac_c)))
atac[["GAM"]] <- CreateAssayObject(counts = gam)
saveRDS(atac, out_atac)

writeLines(paste0(obs$barcode[obs$set == "S1"], "_R"), paste0(prefix, "_S1_R.txt"))
writeLines(paste0(obs$barcode[obs$set == "S1"], "_A"), paste0(prefix, "_S1_A.txt"))
writeLines(paste0(obs$barcode[obs$set == "S2"], "_A"), paste0(prefix, "_S2_A.txt"))
cat(sprintf("%s: RNA %d x %d, ATAC %d x %d, GAM %d genes\n", obs$batch[1],
            nrow(rna), ncol(rna), nrow(atac_c), ncol(atac), nrow(gam)))
