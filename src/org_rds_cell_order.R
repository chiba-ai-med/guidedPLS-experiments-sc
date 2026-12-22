# Cell order of the two preprocessed Organogenesis objects (inputs of the comparison methods), for the row-order check
# of prediction files that carry no cell IDs. Reads only; writes one small CSV.
# Usage: Rscript src/org_rds_cell_order.R <rna_combined.rds> <atac_processed.rds> <out.csv>
suppressPackageStartupMessages(library(SeuratObject))
a <- commandArgs(trailingOnly = TRUE)
r <- readRDS(a[1]); ids_r <- colnames(r); rm(r); invisible(gc())
q <- readRDS(a[2]); ids_a <- colnames(q); rm(q)
write.csv(data.frame(modality = rep(c("RNA", "ATAC"), c(length(ids_r), length(ids_a))), cell_id = c(ids_r, ids_a)), a[3], row.names = FALSE)
cat(length(ids_r), "RNA and", length(ids_a), "ATAC cell IDs written\n")
