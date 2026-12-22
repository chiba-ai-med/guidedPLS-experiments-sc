# =============================================================================
# [Revision] UMAP of the existing Pamona embeddings on PBMC (3,000 + 3,000 nuclei,
# guide g5 = broad lineage), in the grammar of Fig. 3A (src/plot_method_umap_comparison.R):
# rows = modality / coarse-grained cell type / cell type, points only, transparent,
# same UMAP settings, same palettes, no legend (the Fig. 3 legends apply).
# Columns: Pamona with the guide as prior (gamma = 0.5) | Pamona without prior.
# Nothing is re-run; reads output/revision/runs/PBMC_paired/g5/{pamona,pamona_noprior}.
# Usage: Rscript src/rev_plot_pamona_umap.R <outfile.png>
# =============================================================================
suppressPackageStartupMessages({ library(uwot); library(ggplot2); library(RColorBrewer); library(patchwork) })
# Optional 2nd argument: run directory (default: the 3,000-nuclei revision run;
#   output/pamona_full/PBMC_paired/g5 = all 10,000 + 10,000 nuclei).
# Optional 3rd argument: "prior" to draw only the guide-prior column.
args <- commandArgs(trailingOnly = TRUE); outfile <- args[1]
sc <- "output/revision/scenarios/PBMC_paired"; run <- if (length(args) >= 2) args[2] else "output/revision/runs/PBMC_paired/g5"
rna <- read.csv(file.path(sc, "rna_meta.csv")); atac <- read.csv(file.path(sc, "atac_meta.csv"))
methods <- c("Pamona (guide prior)" = "pamona", "Pamona (no prior)" = "pamona_noprior")
if (length(args) >= 3 && args[3] == "prior") methods <- methods[1]
dfs <- lapply(names(methods), function(lab) {
  d <- file.path(run, methods[[lab]])
  z1 <- as.matrix(read.csv(file.path(d, "Z1.csv"))); z2 <- as.matrix(read.csv(file.path(d, "Z2.csv")))
  cells <- read.csv(file.path(d, "cells.csv"))
  i1 <- which(stats::complete.cases(z1)); i2 <- which(stats::complete.cases(z2))
  stopifnot(identical(i1, sort(cells$rna_idx) + 1L), identical(i2, sort(cells$atac_idx) + 1L),   # rows = the recorded subsample
            nrow(z1) == nrow(rna), nrow(z2) == nrow(atac))
  set.seed(42)
  um <- umap(rbind(z1[i1, ], z2[i2, ]), n_neighbors = 30, min_dist = 0.3, metric = "cosine", n_threads = 4)
  data.frame(UMAP1 = um[, 1], UMAP2 = um[, 2], method = lab,
             modality = rep(c("RNA", "ATAC"), c(length(i1), length(i2))),
             celltype = c(rna$celltype[i1], atac$celltype[i2]),
             broad = c(rna$guide_g5[i1], atac$guide_g5[i2]))
})
df <- do.call(rbind, dfs); df$method <- factor(df$method, levels = names(methods))
ct <- sort(unique(c(rna$celltype, atac$celltype))); ct_pal <- setNames(colorRampPalette(brewer.pal(8, "Set2"))(length(ct)), ct)
bl <- sort(unique(c(rna$guide_g5, atac$guide_g5))); bl_pal <- setNames(brewer.pal(max(3, length(bl)), "Dark2")[seq_along(bl)], bl)
mod_pal <- c(RNA = "#1f78b4", ATAC = "#e31a1c")
base_theme <- theme_void() + theme(legend.position = "none", strip.text = element_blank(), plot.title = element_blank(),
  plot.background = element_rect(fill = "transparent", colour = NA), panel.background = element_rect(fill = "transparent", colour = NA))
row <- function(col, pal) ggplot(df, aes(UMAP1, UMAP2, colour = .data[[col]])) + geom_point(size = 0.3, alpha = 0.55) +
  facet_wrap(~method, nrow = 1, scales = "free") + scale_colour_manual(values = pal) + base_theme
p <- row("modality", mod_pal) / row("broad", bl_pal) / row("celltype", ct_pal)
dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
ggsave(outfile, p, width = (if (length(args) >= 2) 6 else 5) * length(methods), height = 5.3 * 3, dpi = 150, bg = "transparent")
cat("wrote", outfile, "\n"); print(table(df$method, df$modality))
