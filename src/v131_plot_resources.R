# =============================================================================
# [guidedPLS 1.3.1] wall time / peak memory per method, same style as
# src/plot_method_summary.R (Dark2, transparent, no x labels, no legend).
# gPLS = guidedPLS 1.3.1 (solver "qr"); the three baselines are the existing
# measurements (not re-run).
#   PBMC, Organogenesis: single jobs run one at a time. gPLS = the unmodified
#     src/run_guidedpls.R (read, fit, label transfer, write) as one process with the
#     1.3.1 library, median of 3 runs (/usr/bin/time: wall, peak RSS).
#   BMMC: median over the revision jobs that have all four methods (run in
#     parallel with other jobs, so only comparable within the panel).
# Usage: Rscript src/v131_plot_resources.R
# Accuracy panels: PBMC cell type, Organogenesis germ layer, BMMC median over the same jobs.
# Writes plot/Figures/**/*_v1.3.1.png and report/v1.3.1/figures/resource_values.csv
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(RColorBrewer) })
methods <- c("gPLS", "Seurat", "Harmony", "Scanorama")
colors <- setNames(brewer.pal(4, "Dark2"), methods)
bench <- function(f) { d <- read.table(f, header = TRUE, sep = "\t"); c(time_sec = d[["s"]][1], mem_gb = d[["max_rss"]][1] / 1024) }
seqt <- read.csv("output/v1.3.1/main/timing/sequential_job_times.csv")
gpls_main <- function(ds) {          # unmodified src/run_guidedpls.R, one process, guidedPLS 1.3.1 (default solver -> "qr")
  s <- seqt[seqt$dataset == ds & seqt$step == "single_process_conda", ]; stopifnot(nrow(s) == 3)
  c(time_sec = median(s$wall_s), mem_gb = median(s$max_rss_mb) / 1024)
}
main_df <- function(ds) {
  v <- rbind(gpls_main(ds), t(sapply(c("seurat", "harmony", "scanorama"), function(m) bench(sprintf("output/%s/benchmark/%s.tsv", ds, m)))))
  data.frame(dataset = ds, method = factor(methods, levels = methods), v, n_jobs = 1, row.names = NULL)
}
bmmc_df <- function() {
  key <- function(dir, m) { f <- Sys.glob(sprintf("%s/benchmark/BMMC_*__%s.tsv", dir, m)); setNames(f, sub(sprintf("__%s.tsv$", m), "", basename(f))) }
  fl <- list(gPLS = key("output/v1.3.1/revision", "gpls"), Seurat = key("output/revision", "seurat"),
             Harmony = key("output/revision", "harmony"), Scanorama = key("output/revision", "scanorama"))
  common <- Reduce(intersect, lapply(fl, names))
  v <- t(sapply(fl, function(f) apply(sapply(f[common], bench), 1, median)))
  # kNN accuracy (RNA labels -> ATAC cells, k = 11) of the same jobs, from the version-specific merged table
  A <- read.csv("report/v1.3.1/revision/tables/all_metrics.csv"); A$key <- paste(A$scenario, A$guide, sep = "__")
  acc <- sapply(c("gpls", "seurat", "harmony", "scanorama"), function(m) { x <- A[A$method == m & A$key %in% common, ]; stopifnot(nrow(x) == length(common)); median(x$rna2atac_acc) })
  data.frame(dataset = "BMMC", method = factor(methods, levels = methods), v, n_jobs = length(common), accuracy = unname(acc), row.names = NULL)
}
base_theme <- theme_minimal(base_size = 36) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.text.y = element_text(size = 36),
        axis.title.y = element_text(size = 42), plot.title = element_blank(), legend.position = "none",
        panel.grid.minor = element_blank(),
        plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA))
mk_bar <- function(df, y_col, y_lab, fmt) {
  lab <- function(v) ifelse(v < 10 & fmt == "%.0f s", sprintf("%.1f s", v), sprintf(fmt, v))
  ggplot(df, aes(method, .data[[y_col]], fill = method)) + geom_col(width = 0.7) +
    geom_text(aes(label = lab(.data[[y_col]])), vjust = -0.4, size = 11) +
    scale_fill_manual(values = colors) + scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    base_theme + labs(x = NULL, y = y_lab)
}
out <- list(PBMC = "plot/Figures/main/Fig3B_pbmc_method", Organogenesis = "plot/Figures/supplementary/Organogenesis/SuppFigS6_organogenesis_method",
            BMMC = "plot/Figures/supplementary/BMMC/SuppFig_bmmc_method")
all <- list(PBMC = main_df("PBMC"), Organogenesis = main_df("Organogenesis"), BMMC = bmmc_df())
for (ds in names(all)) {
  dir.create(dirname(out[[ds]]), recursive = TRUE, showWarnings = FALSE)
  for (f in sprintf("%s_%s_v1.3.1.png", out[[ds]], c("time", "memory"))) stopifnot(!grepl("_(time|memory)\\.png$", f))   # never the existing panels
  ggsave(paste0(out[[ds]], "_time_v1.3.1.png"), mk_bar(all[[ds]], "time_sec", "Wall time (s)", "%.0f s"), width = 8, height = 6, dpi = 150, bg = "transparent")
  ggsave(paste0(out[[ds]], "_memory_v1.3.1.png"), mk_bar(all[[ds]], "mem_gb", "Peak memory (GB)", "%.1f GB"), width = 8, height = 6, dpi = 150, bg = "transparent")
}
# PBMC: cell-type accuracy from the 1.3.1 evaluation table (baseline rows are the old values, unchanged)
mt <- read.csv("output/v1.3.1/main/PBMC/evaluation/metrics.csv")
acc_of <- function(m) { x <- mt[mt$method == m, ]; if ("metric" %in% names(x)) x$value[x$metric == "accuracy"] else x$accuracy }
all$PBMC$accuracy <- sapply(c("guidedpls_germlayer", "seurat", "harmony", "scanorama"), acc_of)
# Organogenesis: germ-layer accuracy, same rule as src/build_org_fig4.R (gPLS guide = stage)
rna <- read.csv("output/Organogenesis/preprocess/rna_metadata.csv"); atac <- read.csv("output/Organogenesis/preprocess/atac_metadata.csv")
ct2gl <- with(rna, tapply(germ_layer, celltype, function(v) names(sort(table(v), decreasing = TRUE))[1]))
pp <- c(gPLS = "output/v1.3.1/main/Organogenesis/guidedpls/stage/predicted_labels.csv", Seurat = "output/Organogenesis/comparison/seurat/predicted_labels.csv",
        Harmony = "output/Organogenesis/comparison/harmony/predicted_labels.csv", Scanorama = "output/Organogenesis/comparison/scanorama/predicted_labels.csv")
all$Organogenesis$accuracy <- sapply(pp, function(f) mean(ct2gl[read.csv(f)$predicted_celltype] == atac$Germ.layer, na.rm = TRUE))
ggsave(paste0(out$PBMC, "_accuracy_v1.3.1.png"), mk_bar(all$PBMC, "accuracy", "kNN accuracy", "%.3f"), width = 8, height = 6, dpi = 150, bg = "transparent")
ggsave(paste0(out$Organogenesis, "_accuracy_v1.3.1.png"), mk_bar(all$Organogenesis, "accuracy", "Germ-layer accuracy", "%.3f"), width = 8, height = 6, dpi = 150, bg = "transparent")
ggsave(paste0(out$BMMC, "_accuracy_v1.3.1.png"), mk_bar(all$BMMC, "accuracy", "kNN accuracy", "%.3f"), width = 8, height = 6, dpi = 150, bg = "transparent")
# PBMC with Pamona as a fifth method (guide as prior, all 10,000 + 10,000 nuclei; output/pamona_full,
# /usr/bin/time wall and peak RSS of the embedding step, 4 threads; evaluated by src/rev_evaluate.py)
pm <- read.csv("output/pamona_full/PBMC_paired/g5/pamona/metrics.csv"); pt <- scan("output/pamona_full/PBMC_paired/g5/logs/pamona.time", quiet = TRUE)
methods5 <- c(methods, "Pamona"); colors <- setNames(brewer.pal(5, "Dark2"), methods5)
pb5 <- rbind(transform(all$PBMC, method = as.character(method)),
             data.frame(dataset = "PBMC", method = "Pamona", time_sec = pt[1], mem_gb = pt[2] / 1024^2, n_jobs = 1, accuracy = pm$rna2atac_acc[1]))
pb5$method <- factor(pb5$method, levels = methods5)
ggsave(paste0(out$PBMC, "_accuracy_v1.3.1_with_pamona.png"), mk_bar(pb5, "accuracy", "kNN accuracy", "%.3f"), width = 9.5, height = 6, dpi = 150, bg = "transparent")
ggsave(paste0(out$PBMC, "_time_v1.3.1_with_pamona.png"), mk_bar(pb5, "time_sec", "Wall time (s)", "%.0f s"), width = 9.5, height = 6, dpi = 150, bg = "transparent")
ggsave(paste0(out$PBMC, "_memory_v1.3.1_with_pamona.png"), mk_bar(pb5, "mem_gb", "Peak memory (GB)", "%.1f GB"), width = 9.5, height = 6, dpi = 150, bg = "transparent")
lg <- ggplot(data.frame(method = factor(methods5, levels = methods5), x = 1, y = 1), aes(x, y, fill = method)) + geom_col() +
  scale_fill_manual(values = colors, name = NULL) + theme_void(base_size = 16) +
  theme(legend.text = element_text(size = 14), legend.background = element_rect(fill = "transparent", colour = NA))
ggsave("plot/Figures/main/Fig3_method_legend_with_pamona.png", cowplot::ggdraw(cowplot::get_legend(lg)), width = 2.4, height = 2.6, dpi = 150, bg = "transparent")
all$PBMC_with_pamona <- transform(pb5, dataset = "PBMC_with_pamona")
dir.create("report/v1.3.1/figures", showWarnings = FALSE)
res <- do.call(rbind, all); write.csv(res, "report/v1.3.1/figures/resource_values.csv", row.names = FALSE); print(res, digits = 4)
