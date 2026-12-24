# =============================================================================
# [Final revision, guidedPLS 1.3.1] Fig. 4 (PBMC), Fig. S6 (Organogenesis),
# Fig. S7 (BMMC) and the PBMC prediction panels (S3-S5) that depend on the
# guided-PLS labels. guided-PLS = valid components only.
# All numbers come from report/final_v131/tables/*.csv (src/final_tables.py);
# UMAPs are computed from the embedding files with the settings of the earlier
# figures (uwot, 30 neighbours, min_dist 0.3, cosine, seed 42).
# Fig. S6 (five methods since 2026-12-24): the gPLS column shows its two valid scores directly
# (standardised within modality), not a UMAP; Pamona (stage as prior) is the fifth column.
# Panels keep the existing grammar (Dark2 method colours, method order, points
# only / no x labels, transparent, legends as separate files); a labelled
# composite is written next to them. Every panel: 300 dpi PNG + PDF.
# Usage: Rscript src/final_figures.R [fig4|fig4_legend|figS6|figS6_scoring|figS6_stage_legend|figS7|pbmc_supp|all]
#   figS6_stage_legend: as figS6_scoring, plus the stage legend file.
#   figS6_scoring: only the Fig. S6 files that depend on the germ-layer scoring (UMAP germ-layer colours,
#   accuracy, F1, germ-layer legend, composite); the time / memory panels and the other legends are left untouched.
# =============================================================================
suppressPackageStartupMessages({ library(uwot); library(ggplot2); library(dplyr); library(tidyr); library(RColorBrewer); library(patchwork); library(cowplot); library(ggalluvial) })
what <- commandArgs(trailingOnly = TRUE); if (!length(what)) what <- "all"
do <- function(x) "all" %in% what || x %in% what
TB <- "report/final_v131/tables"; FO <- "output/final_v131"
MAIN <- "plot/Figures/main"; SP <- "plot/Figures/supplementary/PBMC"; SO <- "plot/Figures/supplementary/Organogenesis"; SB <- "plot/Figures/supplementary/BMMC"
for (d in c(MAIN, SP, SO, SB, "report/final_v131")) dir.create(d, recursive = TRUE, showWarnings = FALSE)
DARK <- brewer.pal(8, "Dark2")
COL <- c(gPLS = DARK[1], Seurat = DARK[2], Harmony = DARK[3], Scanorama = DARK[4], Pamona = DARK[5],
         "aggrPCA (unit)" = DARK[6], "aggrPCA (LS)" = DARK[7], "Guide only" = DARK[8])
mod_pal <- c(RNA = "#1f78b4", ATAC = "#e31a1c")
TR <- element_rect(fill = "transparent", colour = NA)
written <- character(0)
save2 <- function(file, p, width, height, raster_pdf = FALSE, bg = "transparent") {   # PNG (300 dpi) + PDF
  stopifnot(!file.exists(paste0(file, ".png")) || grepl("/(Fig4|FigS[3-7])[^/]*$", file))     # only ever (re)writes this script's own files
  ggsave(paste0(file, ".png"), p, width = width, height = height, dpi = 300, bg = bg, limitsize = FALSE)
  if (raster_pdf) {            # dense scatter: PDF that embeds the 300 dpi raster (no ggrastr here)
    img <- png::readPNG(paste0(file, ".png")); pdf(paste0(file, ".pdf"), width = width, height = height, bg = "transparent")
    grid::grid.raster(img, interpolate = TRUE); dev.off()
  } else ggsave(paste0(file, ".pdf"), p, width = width, height = height, device = cairo_pdf, bg = bg, limitsize = FALSE)
  written <<- c(written, paste0(file, c(".png", ".pdf")))
}
bar_theme <- theme_minimal(base_size = 36) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.text.y = element_text(size = 36), axis.title.y = element_text(size = 36),
        plot.title = element_blank(), legend.position = "none", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        plot.background = TR, panel.background = TR)
mk_bar <- function(df, y, ylab, lab, mark = NULL) {       # mark: character column appended to the value label (measurement-scope symbols)
  df$lab <- lab(df[[y]]); if (!is.null(mark)) df$lab <- paste0(df$lab, df[[mark]])
  ggplot(df, aes(method, .data[[y]], fill = method)) + geom_col(width = 0.7) + geom_text(aes(label = lab), vjust = -0.4, size = 10) +
    scale_fill_manual(values = COL) + scale_y_continuous(expand = expansion(mult = c(0, 0.18))) + bar_theme + labs(x = NULL, y = ylab)
}
umap_theme <- theme_void() + theme(legend.position = "none", strip.text = element_blank(), plot.title = element_blank(), plot.background = TR, panel.background = TR)
run_umap <- function(path) {
  d <- read.csv(path, stringsAsFactors = FALSE)
  emb <- as.matrix(d[, setdiff(colnames(d), c("cell_id", "modality", "celltype")), drop = FALSE]); stopifnot(all(is.finite(emb)))
  set.seed(42); um <- umap(emb, n_neighbors = 30, min_dist = 0.3, metric = "cosine", n_threads = 4)
  list(d = d, um = um, n_dim = ncol(emb))
}
v_legend <- function(values, name, ncol = 1) {
  df <- data.frame(label = factor(names(values), levels = names(values)), x = seq_along(values), y = 1)
  pl <- ggplot(df, aes(x, y, fill = label)) + geom_point(size = 6, shape = 21, colour = "white", stroke = 0.5) +
    scale_fill_manual(values = values, name = name, guide = guide_legend(ncol = ncol, byrow = TRUE, override.aes = list(size = 7))) + theme_void(base_size = 16) +
    theme(legend.position = "right", legend.key = TR, legend.background = TR, legend.text = element_text(size = 14), legend.title = element_text(size = 15, face = "bold"), plot.background = TR)
  cowplot::ggdraw(cowplot::get_legend(pl)) + theme(plot.background = TR)
}
tag <- function(p, t) p + labs(tag = t) + theme(plot.tag = element_text(size = 34, face = "bold"), plot.tag.position = "topleft", plot.margin = margin(t = 10, r = 10, b = 30, l = 10))
fmt_s <- function(v) ifelse(v < 10, sprintf("%.1f s", v), paste0(formatC(round(v), format = "d", big.mark = ","), " s"))

# ============================================================================= Fig. 4 (PBMC)
if ("fig4_legend" %in% what && !do("fig4")) {                # only the method legend of Fig. 4 (no data needed besides the method table)
  FIG4_LEGEND_ONLY <- TRUE
} else FIG4_LEGEND_ONLY <- FALSE
if (do("fig4") || FIG4_LEGEND_ONLY) {
  t4 <- read.csv(file.path(TB, "fig4b_pbmc_methods.csv"), stringsAsFactors = FALSE); methods <- t4$method
  stopifnot(identical(methods, c("gPLS", "Seurat", "Harmony", "Scanorama", "Pamona")), all(t4$n_atac == 10000), all(t4$direction == "RNA->ATAC"))
  t4$method <- factor(t4$method, levels = methods)
  stopifnot(grepl("median of 3", t4$cost_scope[1]), all(grepl("not re-measured", t4$cost_scope[2:4])), t4$cost_scope_code[5] == "embedding_only")
  t4$mark <- c("", "\u2021", "\u2021", "\u2021", "\u2020")      # scope of each cost measurement, from the cost_scope column checked above
  # method legend with the prediction rule of each method and the cost footnote
  short <- c(gPLS = "gPLS: kNN (k = 11) in the latent space", Seurat = "Seurat: TransferData (anchors)", Harmony = "Harmony: kNN (k = 11) in the embedding",
             Scanorama = "Scanorama: kNN (k = 11) in the embedding", Pamona = "Pamona (guide prior): kNN (k = 11) in the embedding")
  lg <- ggplot(data.frame(m = factor(short[methods], levels = short[methods]), x = 1, y = 1), aes(x, y, fill = m)) + geom_col() + scale_fill_manual(values = setNames(COL[methods], short[methods]), name = "Method: label transfer") +
    theme_void(base_size = 16) + theme(legend.text = element_text(size = 14), legend.title = element_text(size = 15, face = "bold"), legend.background = TR, plot.background = TR)
  leg_m <- cowplot::ggdraw(cowplot::get_legend(lg)) + cowplot::draw_label("Time and memory (different intervals; not a speed ranking):\ngPLS: from reading the prepared matrices to the written output, 1 thread, median of 3 runs.\n\u2021 from reading the preprocessed objects to the written output, one earlier run.\n\u2020 embedding step only (PCA and label transfer not included), one run.", x = 0.03, y = 0.16, hjust = 0, size = 10.5, lineheight = 1.05) + theme(plot.background = TR)
  save2(file.path(MAIN, "Fig4_method_legend"), leg_m, 7.6, 3.8)
  if (!FIG4_LEGEND_ONLY) {
  rna <- read.csv("output/PBMC/preprocess/rna_metadata.csv", stringsAsFactors = FALSE); atac <- read.csv("output/PBMC/preprocess/atac_metadata.csv", stringsAsFactors = FALSE)
  meta <- rbind(rna[, c("cell_id", "celltype", "broad_lineage")], atac[, c("cell_id", "celltype", "broad_lineage")])
  emb <- c(gPLS = file.path(FO, "PBMC/guidedpls/germlayer/embeddings.csv"), Seurat = "output/PBMC/comparison/seurat/embeddings.csv", Harmony = "output/PBMC/comparison/harmony/embeddings.csv",
           Scanorama = "output/PBMC/comparison/scanorama/embeddings.csv", Pamona = file.path(FO, "PBMC/pamona_full_prior/embeddings.csv"))
  chk <- list(); um <- list()
  for (m in methods) {
    r <- run_umap(emb[[m]]); i <- match(r$d$cell_id, meta$cell_id)
    chk[[m]] <- data.frame(figure = "Fig. 4a", method = m, embedding = emb[[m]], n_cells = nrow(r$d), n_dims_used = r$n_dim, n_rna = sum(r$d$modality == "RNA"), n_atac = sum(r$d$modality == "ATAC"),
                           all_cell_ids_in_metadata = !anyNA(i), same_cell_set = setequal(r$d$cell_id, meta$cell_id), celltype_identical_to_metadata = identical(r$d$celltype, meta$celltype[i]))
    stopifnot(chk[[m]]$same_cell_set, chk[[m]]$celltype_identical_to_metadata, nrow(r$d) == 20000)       # reuse of the old embeddings requires identical cells and annotation
    um[[m]] <- data.frame(UMAP1 = r$um[, 1], UMAP2 = r$um[, 2], method = m, modality = r$d$modality, celltype = r$d$celltype, coarse = meta$broad_lineage[i])
  }
  stopifnot(chk$gPLS$n_dims_used == t4$n_components[1])
  A <- bind_rows(um); A$method <- factor(A$method, levels = methods)
  ct <- sort(unique(A$celltype)); ct_pal <- setNames(colorRampPalette(brewer.pal(8, "Set2"))(length(ct)), ct)
  bl <- sort(unique(A$coarse)); bl_pal <- setNames(brewer.pal(max(3, length(bl)), "Dark2")[seq_along(bl)], bl)
  row <- function(col, pal) ggplot(A, aes(UMAP1, UMAP2, colour = .data[[col]])) + geom_point(size = 0.3, alpha = 0.55) + facet_wrap(~method, nrow = 1, scales = "free") + scale_colour_manual(values = pal) + umap_theme
  p_a <- (row("modality", mod_pal) / row("coarse", bl_pal) / row("celltype", ct_pal)) & theme(plot.background = TR)
  save2(file.path(MAIN, "Fig4a_pbmc_method_umap"), p_a, 6 * length(methods), 15.9, raster_pdf = TRUE)
  p_acc <- mk_bar(t4, "accuracy", "Label transfer accuracy", function(v) sprintf("%.3f", v))
  p_time <- mk_bar(t4, "wall_s", "Wall time (s)", fmt_s, "mark"); p_mem <- mk_bar(t4, "peak_memory_gb", "Peak memory (GB)", function(v) sprintf("%.1f GB", v), "mark")
  save2(file.path(MAIN, "Fig4b_pbmc_method_accuracy"), p_acc, 9.5, 6); save2(file.path(MAIN, "Fig4b_pbmc_method_time"), p_time, 9.5, 6); save2(file.path(MAIN, "Fig4b_pbmc_method_memory"), p_mem, 9.5, 6)
  save2(file.path(MAIN, "Fig4_umap_legend_modality"), v_legend(mod_pal, "Modality"), 4, 1.6); save2(file.path(MAIN, "Fig4_umap_legend_coarse_celltype"), v_legend(bl_pal, "Coarse-grained cell type"), 4, 3)
  save2(file.path(MAIN, "Fig4_umap_legend_celltype"), v_legend(ct_pal, "Cell type"), 4, 5.6)
  # labelled composite
  strip <- theme(strip.text = element_text(size = 26, face = "bold", margin = margin(b = 8)))
  ra <- function(col, pal, name, first = FALSE) row(col, pal) + (if (first) strip else theme()) + guides(colour = guide_legend(override.aes = list(size = 6, alpha = 1), ncol = 1)) +
    scale_colour_manual(values = pal, name = name) + theme(legend.position = "right", legend.text = element_text(size = 18), legend.title = element_text(size = 20, face = "bold"), legend.justification = "left")
  xa <- theme(axis.text.x = element_text(size = 26, angle = 30, hjust = 1, colour = "black"), axis.title.y = element_text(size = 30), plot.margin = margin(t = 10, r = 20, b = 10, l = 20))
  comp <- tag(wrap_elements(full = ra("modality", mod_pal, "Modality", TRUE) / ra("coarse", bl_pal, "Coarse-grained\ncell type (guide)") / ra("celltype", ct_pal, "Cell type")), "a") /
          tag(wrap_elements(full = (p_acc + xa) | (p_time + xa) | (p_mem + xa)), "b") + plot_layout(heights = c(3.1, 1)) +
          plot_annotation(caption = "Label transfer: Seurat = TransferData; the others = kNN (k = 11) in each embedding.   Time and memory: gPLS = whole job, median of 3 runs;  \u2021 whole job, one earlier run, not re-measured;  \u2020 embedding step only (PCA and label transfer not included), one run.",
                          theme = theme(plot.caption = element_text(size = 20, hjust = 0, margin = margin(t = 30))))
  save2(file.path(MAIN, "Fig4_pbmc_composite"), comp, 34, 28, raster_pdf = TRUE, bg = "white")
  write.csv(bind_rows(chk), "report/final_v131/tables/fig4a_umap_inputs_check.csv", row.names = FALSE)
  }
}

# ============================================================================= PBMC S3-S5 (prediction panels)
if (do("pbmc_supp")) {
  atac <- read.csv("output/PBMC/preprocess/atac_metadata.csv", stringsAsFactors = FALSE)
  pf <- c(gPLS = file.path(FO, "PBMC/guidedpls/germlayer/predicted_labels.csv"), Pamona = file.path(FO, "PBMC/pamona_full_prior/predicted_labels.csv"))
  for (m in names(pf)) {                 # only the panels whose labels changed or are new; Seurat / Harmony / Scanorama panels are unchanged
    pr <- read.csv(pf[[m]], stringsAsFactors = FALSE)$predicted_celltype; stopifnot(length(pr) == nrow(atac))
    df <- data.frame(true = atac$celltype, pred = pr) |> count(true, pred, name = "Freq"); total <- sum(df$Freq)
    df <- df %>% filter(Freq >= max(1, 0.005 * total)); df$correct <- df$true == df$pred
    lv <- union(df %>% group_by(true) %>% summarise(s = sum(Freq)) %>% arrange(desc(s)) %>% pull(true), df %>% group_by(pred) %>% summarise(s = sum(Freq)) %>% arrange(desc(s)) %>% pull(pred))
    df$true <- factor(df$true, levels = lv); df$pred <- factor(df$pred, levels = lv)
    pa <- ggplot(df, aes(y = Freq, axis1 = true, axis2 = pred)) + geom_alluvium(aes(fill = correct), width = 1/8, alpha = 0.7) + geom_stratum(width = 1/8, fill = "grey90", colour = "grey40") +
      geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.4) + scale_x_discrete(limits = c("True", "Predicted"), expand = c(.05, .05)) +
      scale_fill_manual(values = c(`TRUE` = "#2c7fb8", `FALSE` = "#e6550d"), labels = c(`TRUE` = "Correct", `FALSE` = "Misclassified"), name = NULL) + theme_minimal(base_size = 11) +
      theme(panel.grid = element_blank(), axis.text.y = element_blank(), axis.title = element_blank(), legend.position = "top", plot.title = element_text(face = "bold")) +
      labs(title = paste("Label flow \u2014", m), subtitle = "Links <0.5% of all cells removed for readability")
    save2(file.path(SP, paste0("FigS3_pbmc_alluvial_", tolower(m))), pa, 8, max(6, 0.18 * length(lv) + 3), bg = "white")
    al <- sort(union(unique(atac$celltype), unique(pr)))
    cf <- as.data.frame(table(True = factor(atac$celltype, levels = al), Predicted = factor(pr, levels = al))) %>% group_by(True) %>% mutate(Proportion = Freq / sum(Freq)) %>% ungroup()
    pc <- ggplot(cf, aes(Predicted, True, fill = Proportion)) + geom_tile() + scale_fill_gradient(low = "white", high = "#2166AC", limits = c(0, 1)) + theme_minimal(base_size = 10) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7), axis.text.y = element_text(size = 7)) + labs(title = paste("Confusion Matrix:", m), x = "Predicted Cell Type", y = "True Cell Type")
    save2(file.path(SP, paste0("FigS4_pbmc_confusion_", tolower(m))), pc, 12, 10, bg = "white")
  }
  f1 <- read.csv(file.path(TB, "figS5_pbmc_per_celltype_f1.csv"), stringsAsFactors = FALSE); f1$method <- factor(f1$method, levels = c("gPLS", "Seurat", "Harmony", "Scanorama", "Pamona"))
  f1$celltype <- factor(f1$celltype, levels = f1 %>% group_by(celltype) %>% summarise(m = mean(f1)) %>% arrange(m) %>% pull(celltype))
  ph <- ggplot(f1, aes(method, celltype, fill = f1)) + geom_tile(colour = "white", linewidth = 0.2) + geom_text(aes(label = sprintf("%.2f", f1)), colour = ifelse(f1$f1 > 0.5, "white", "grey20"), size = 2.6) +
    scale_fill_gradient2(low = "#f7fbff", mid = "#6baed6", high = "#08306b", midpoint = 0.5, limits = c(0, 1), name = "F1") + theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 8), panel.grid = element_blank(), plot.title = element_text(face = "bold")) +
    labs(x = NULL, y = NULL, title = "Per-class F1 score (method \u00d7 cell type)", subtitle = "Cell types ordered by mean F1 across methods")
  save2(file.path(SP, "FigS5_pbmc_per_class_f1_heatmap"), ph, 7.5, 6, bg = "white")
}

# ============================================================================= Fig. S6 (Organogenesis)
if (do("figS6") || any(c("figS6_scoring", "figS6_stage_legend") %in% what)) {
  # Five methods (Pamona with the stage as prior added 2026-12-24). The gPLS column is NOT a UMAP: with two valid components the
  # two scores, standardised within each modality (the input of its label transfer), are plotted directly. The other four columns are
  # cosine UMAPs. Every target of this block (figS6, figS6_scoring, figS6_stage_legend) draws the same five columns.
  full6 <- do("figS6")                                  # FALSE: write only the files that depend on the germ-layer scoring
  source("src/org_germ_layer.R"); gl_map <- load_germ_layer_map()
  t6 <- read.csv(file.path(TB, "figS6_organogenesis_methods.csv"), stringsAsFactors = FALSE); methods <- t6$method
  stopifnot(identical(methods, c("gPLS", "Seurat", "Harmony", "Scanorama", "Pamona")), all(t6$denominator == t6$n_atac), all(t6$n_atac == 9977)); t6$method <- factor(t6$method, levels = methods)
  stopifnot(grepl("median of 3", t6$cost_scope[1]), all(grepl("not re-measured", t6$cost_scope[2:4])), grepl("embedding step only", t6$cost_scope[5]), grepl("one run", t6$cost_scope[5]))
  t6$mark <- c("", "\u2021", "\u2021", "\u2021", "\u2020")
  rna <- read.csv("output/Organogenesis/preprocess/rna_metadata.csv", stringsAsFactors = FALSE); atac <- read.csv("output/Organogenesis/preprocess/atac_metadata.csv", stringsAsFactors = FALSE)
  emb <- c(gPLS = file.path(FO, "Organogenesis/guidedpls/stage/embeddings.csv"), Seurat = "output/Organogenesis/comparison/seurat/embeddings.csv",
           Harmony = "output/Organogenesis/comparison/harmony/embeddings.csv", Scanorama = "output/Organogenesis/comparison/scanorama/embeddings.csv",
           Pamona = file.path(FO, "Organogenesis/pamona_stage/embeddings.csv"))
  rna$germ_layer_table <- map_germ_layer(rna$celltype, gl_map)        # RNA germ layer from the shared table (not the column of the metadata file)
  stopifnot(length(unique(t6$mapping_sha256)) == 1, !anyNA(atac$Germ.layer), all(atac$Germ.layer %in% ORG_GERM_LAYER_CLASSES))
  # Coordinates. Seurat / Harmony / Scanorama: the cosine UMAP kept in figS6_umap_coords.csv (never overwritten; matched by cell ID).
  # Pamona: one cosine UMAP of its 30 dimensions with the same settings, kept in its own file. gPLS: no UMAP (see above).
  coord_f <- file.path(FO, "Organogenesis/figS6_umap_coords.csv"); pam_f <- file.path(FO, "Organogenesis/figS6_umap_coords_pamona.csv")
  cache <- if (file.exists(coord_f)) read.csv(coord_f, stringsAsFactors = FALSE) else NULL
  by_id <- function(co, ids) { stopifnot(!anyDuplicated(co$cell_id), setequal(co$cell_id, ids)); as.matrix(co[match(ids, co$cell_id), c("UMAP1", "UMAP2")]) }
  shown <- c(gPLS = "Scores 1 and 2 (standardised within modality)", Seurat = "UMAP 1 and 2", Harmony = "UMAP 1 and 2", Scanorama = "UMAP 1 and 2", Pamona = "UMAP 1 and 2")
  shown2 <- sub(" (", "\n(", shown, fixed = TRUE); shown2[!grepl("\n", shown2)] <- paste0(shown2[!grepl("\n", shown2)], "\n ")      # two lines under every method name in the composite
  um <- list(); chk <- list(); new_cache <- list()
  for (m in methods) {
    d0 <- read.csv(emb[[m]], stringsAsFactors = FALSE); num <- setdiff(colnames(d0), c("cell_id", "modality", "celltype")); stopifnot(!anyDuplicated(d0$cell_id))
    if (m == "gPLS") {
      stopifnot(identical(num, c("gPLS_1", "gPLS_2")))
      xy <- as.matrix(d0[, num]); for (mo in c("RNA", "ATAC")) xy[d0$modality == mo, ] <- apply(as.matrix(d0[d0$modality == mo, num]), 2, scale)     # as standardize_scores() in src/final_rank_utils.R
      src <- "two valid components, standardised within modality (no UMAP)"
    } else if (m == "Pamona") {
      md5 <- unname(tools::md5sum(emb[[m]])); pc <- if (file.exists(pam_f)) read.csv(pam_f, stringsAsFactors = FALSE) else NULL
      if (!is.null(pc) && identical(unique(pc$embedding_md5), md5) && setequal(pc$cell_id, d0$cell_id)) { xy <- by_id(pc, d0$cell_id); src <- "cosine UMAP of the 30 dimensions, kept coordinates (own file)" } else {
        r <- run_umap(emb[[m]]); stopifnot(identical(r$d$cell_id, d0$cell_id), r$n_dim == 30); xy <- r$um
        write.csv(data.frame(method = m, cell_id = d0$cell_id, UMAP1 = xy[, 1], UMAP2 = xy[, 2], embedding_md5 = md5), pam_f, row.names = FALSE); src <- "cosine UMAP of the 30 dimensions, computed in this run (own file)"
      }
    } else if (!is.null(cache) && m %in% cache$method) { xy <- by_id(cache[cache$method == m, ], d0$cell_id); src <- "cosine UMAP, kept coordinates (figS6_umap_coords.csv)"
    } else { r <- run_umap(emb[[m]]); xy <- r$um; new_cache[[m]] <- data.frame(method = m, cell_id = d0$cell_id, UMAP1 = xy[, 1], UMAP2 = xy[, 2]); src <- "cosine UMAP, computed in this run" }
    stopifnot(nrow(xy) == nrow(d0), all(is.finite(xy)))
    rid <- match(d0$cell_id, rna$cell_id); aid <- match(d0$cell_id, atac$cell_id); stopifnot(xor(is.na(rid), is.na(aid)), identical(is.na(aid), d0$modality == "RNA"))
    chk[[m]] <- data.frame(figure = "Fig. S6", method = m, embedding = emb[[m]], n_cells = nrow(d0), n_dims_used = length(num), n_rna = sum(d0$modality == "RNA"), n_atac = sum(d0$modality == "ATAC"),
                           all_cell_ids_in_metadata = all(!is.na(rid) | !is.na(aid)), same_cell_set = setequal(d0$cell_id, c(rna$cell_id, atac$cell_id)), shown_as = shown[[m]], coordinates = src)
    stopifnot(chk[[m]]$all_cell_ids_in_metadata, chk[[m]]$same_cell_set, chk[[m]]$n_rna == 10000, chk[[m]]$n_atac == 9977)
    um[[m]] <- data.frame(cell_id = d0$cell_id, UMAP1 = xy[, 1], UMAP2 = xy[, 2], method = m, modality = d0$modality,
                          stage = ifelse(!is.na(rid), rna$Stage[rid], atac$Stage[aid]), germ_layer = ifelse(!is.na(rid), rna$germ_layer_table[rid], atac$Germ.layer[aid]))
  }
  if (is.null(cache) && length(new_cache)) write.csv(bind_rows(new_cache), coord_f, row.names = FALSE)      # only when the file does not exist; an existing file is never rewritten
  stopifnot(chk$gPLS$n_dims_used == t6$n_components[1], chk$Pamona$n_dims_used == t6$n_components[5])
  A <- bind_rows(um); A$method <- factor(A$method, levels = methods)
  write.csv(A[, c("method", "cell_id", "UMAP1", "UMAP2")], file.path(FO, "Organogenesis/figS6_plotted_coords.csv"), row.names = FALSE)      # what is drawn (for tests/check_final_results.py)
  # stage: colours fixed by name (the same colour per stage as before); order of the legend = developmental order, not string order
  st_pal <- c("E8.5" = "#FEB24C", "E9.5" = "#F03B20", "E10.5" = "#FFEDA0"); stopifnot(setequal(unique(A$stage), names(st_pal)), identical(unname(st_pal[c("E10.5", "E8.5", "E9.5")]), brewer.pal(3, "YlOrRd")))
  A$stage <- factor(A$stage, levels = names(st_pal))
  gl_pal <- setNames(brewer.pal(6, "Dark2"), c(ORG_GERM_LAYER_CLASSES, "Unknown")); stopifnot(all(A$germ_layer %in% names(gl_pal)))   # colours fixed by name
  # panel a as a separate file: 3 rows x 5 columns, the three rows of a column share the coordinates
  row <- function(col, pal) ggplot(A, aes(UMAP1, UMAP2, colour = .data[[col]])) + geom_point(size = 0.3, alpha = 0.55) + facet_wrap(~method, nrow = 1, scales = "free") + scale_colour_manual(values = pal) + umap_theme
  save2(file.path(SO, "FigS6_organogenesis_method_umap_gpls_as_scores"), (row("modality", mod_pal) / row("stage", st_pal) / row("germ_layer", gl_pal)) & theme(plot.background = TR), 6 * length(methods), 16, raster_pdf = TRUE)
  p_acc <- mk_bar(t6, "germ_layer_accuracy", "Germ-layer accuracy", function(v) sprintf("%.3f", v)); p_time <- mk_bar(t6, "wall_s", "Wall time (s)", fmt_s, "mark")
  p_mem <- mk_bar(t6, "peak_memory_gb", "Peak memory (GB)", function(v) sprintf("%.1f GB", v), "mark")
  save2(file.path(SO, "FigS6_organogenesis_method_accuracy"), p_acc, 9.5, 6)
  if (full6) { save2(file.path(SO, "FigS6_organogenesis_method_time"), p_time, 9.5, 6); save2(file.path(SO, "FigS6_organogenesis_method_memory"), p_mem, 9.5, 6) }
  f1 <- read.csv(file.path(TB, "figS6_organogenesis_per_germ_layer_f1.csv"), stringsAsFactors = FALSE); stopifnot(setequal(f1$method, methods), nrow(f1) == 5 * length(methods)); f1$method <- factor(f1$method, levels = methods)
  f1$germ_layer <- factor(f1$germ_layer, levels = f1 %>% group_by(germ_layer) %>% summarise(m = mean(f1)) %>% arrange(m) %>% pull(germ_layer))
  ph <- ggplot(f1, aes(method, germ_layer, fill = f1)) + geom_tile(colour = "white", linewidth = 0.3) + geom_text(aes(label = sprintf("%.2f", f1)), colour = ifelse(f1$f1 > 0.5, "white", "grey20"), size = 7) +
    scale_fill_gradient2(low = "#f7fbff", mid = "#6baed6", high = "#08306b", midpoint = 0.5, limits = c(0, 1), name = "F1") + theme_minimal(base_size = 22) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(), plot.title = element_blank(), plot.background = TR, panel.background = TR) + labs(x = NULL, y = NULL)
  save2(file.path(SO, "FigS6_organogenesis_per_class_f1_heatmap"), ph, 10.5, 5)
  if (full6) {
    save2(file.path(SO, "FigS6_organogenesis_method_legend"), v_legend(COL[methods], NULL, ncol = 2), 5, 2.2)
    save2(file.path(SO, "FigS6_organogenesis_umap_legend_modality"), v_legend(mod_pal, "Modality"), 4, 1.6)
  }
  if (full6 || "figS6_stage_legend" %in% what) save2(file.path(SO, "FigS6_organogenesis_umap_legend_stage"), v_legend(st_pal, "Stage"), 4, 2)
  save2(file.path(SO, "FigS6_organogenesis_umap_legend_germlayer"), v_legend(gl_pal, "Germ layer"), 4, 3.4)
  # labelled composite: one plot per method and row, so that each column can carry what its axes are under the method name
  head_th <- theme(plot.title = element_text(size = 26, face = "bold", hjust = 0.5, margin = margin(b = 4)), plot.subtitle = element_text(size = 21, hjust = 0.5, lineheight = 0.95, margin = margin(b = 8)))
  cell <- function(m, col, pal, name, first) {
    p <- ggplot(A[A$method == m, ], aes(UMAP1, UMAP2, colour = .data[[col]])) + geom_point(size = 0.3, alpha = 0.55) + scale_colour_manual(values = pal, name = name) +
      guides(colour = guide_legend(override.aes = list(size = 6, alpha = 1), ncol = 1)) + umap_theme +
      theme(legend.position = "right", legend.text = element_text(size = 18), legend.title = element_text(size = 20, face = "bold"), legend.justification = "left")
    if (first) p + labs(title = m, subtitle = shown2[[m]]) + head_th else p
  }
  ra <- function(col, pal, name, first = FALSE) wrap_plots(lapply(methods, cell, col = col, pal = pal, name = name, first = first), nrow = 1, guides = "collect")
  xa <- theme(axis.text.x = element_text(size = 26, angle = 30, hjust = 1, colour = "black"), axis.title.y = element_text(size = 30), plot.margin = margin(t = 10, r = 20, b = 10, l = 20))
  cap <- sprintf(paste0("gPLS: guide = stage, %d valid components of %d; its two scores are shown directly (no UMAP). Other columns: UMAP (cosine) of the embedding. Pamona: stage as prior, all %s RNA and %s ATAC cells.\n",
                        "Germ layer of an RNA cell type: group table of the RNA atlas (2 of 67 types unresolved = Unknown, counted as errors); all %s ATAC cells scored.\n",
                        "Time and memory (different intervals, not a speed ranking): gPLS = from the prepared matrices to the written output, median of 3 runs;  \u2021 from the preprocessed objects to the written output, one earlier run;\n",
                        "\u2020 embedding step only (from 30 principal components per modality to the written embedding; PCA and label transfer not included), one run."),
                 t6$n_components[1], 3L, formatC(chk$Pamona$n_rna, big.mark = ","), formatC(chk$Pamona$n_atac, big.mark = ","), formatC(t6$denominator[1], big.mark = ","))
  comp <- tag(wrap_elements(full = ra("modality", mod_pal, "Modality", TRUE) / ra("stage", st_pal, "Stage (guide)") / ra("germ_layer", gl_pal, "Germ layer") + plot_layout(heights = c(1.13, 1, 1))), "a") /
          tag(wrap_elements(full = (p_acc + xa) | (p_time + xa) | (p_mem + xa)), "b") + plot_layout(heights = c(3.1, 1)) +
          plot_annotation(caption = cap, theme = theme(plot.caption = element_text(size = 20, hjust = 0, margin = margin(t = 30))))
  save2(file.path(SO, "FigS6_organogenesis_composite"), comp, 34, 28.6, raster_pdf = TRUE, bg = "white")
  ggsave(file.path(SO, "FigS6_organogenesis_composite_preview.png"), comp, width = 34, height = 28.6, dpi = 60, bg = "white", limitsize = FALSE)      # light preview (2,040 px wide)
  written <- c(written, file.path(SO, "FigS6_organogenesis_composite_preview.png"))
  write.csv(bind_rows(chk), "report/final_v131/tables/figS6_umap_inputs_check.csv", row.names = FALSE)
}

# ============================================================================= Fig. S7 (BMMC)
if (do("figS7")) {
  pts <- read.csv(file.path(TB, "figS7_bmmc_scenario_points.csv"), stringsAsFactors = FALSE); cm <- read.csv(file.path(TB, "figS7_bmmc_class_means.csv"), stringsAsFactors = FALSE)
  ml <- c("gPLS", "aggrPCA (unit)", "aggrPCA (LS)", "Guide only", "Seurat", "Harmony", "Scanorama", "Pamona")
  cl <- unique(cm$class_label); stopifnot(length(cl) == 5, setequal(unique(pts$method_label), ml), all(cm$n_missing == 0))
  n_of <- cm %>% distinct(class_label, n_scenarios); stopifnot(identical(n_of$n_scenarios, c(11L, 11L, 8L, 20L, 20L)))
  facet_lab <- setNames(sprintf("%s\n(n = %d)", n_of$class_label, n_of$n_scenarios), n_of$class_label)
  pts$method_label <- factor(pts$method_label, levels = ml); cm$method_label <- factor(cm$method_label, levels = ml)
  pts$class_label <- factor(pts$class_label, levels = cl); cm$class_label <- factor(cm$class_label, levels = cl)
  set.seed(42)
  p7 <- ggplot(pts, aes(method_label, rna2atac_acc, colour = method_label)) +
    geom_point(position = position_jitter(width = 0.18, height = 0), size = 1.6, alpha = 0.55) +
    geom_crossbar(data = cm, aes(y = mean_accuracy, ymin = mean_accuracy, ymax = mean_accuracy), width = 0.75, linewidth = 0.55, colour = "black") +
    geom_text(data = cm, aes(y = 1.0, label = sprintf("%.2f", mean_accuracy)), colour = "black", size = 3.3, angle = 90, hjust = 1) +
    facet_wrap(~class_label, nrow = 1, labeller = as_labeller(facet_lab)) + scale_colour_manual(values = COL[ml]) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = expansion(mult = c(0, 0.01))) + theme_minimal(base_size = 15) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 50, hjust = 1, colour = "black", size = 11), panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          strip.text = element_text(size = 13, face = "bold"), panel.spacing.x = unit(1.1, "lines"), plot.caption = element_text(size = 10.5, hjust = 0, colour = "grey20")) +
    labs(x = NULL, y = "Label transfer accuracy (RNA \u2192 ATAC)",
         caption = "Points: scenarios (pairs of an RNA and an ATAC cell set; 2,000 + 2,000 nuclei, guide with 6 categories). Black bar and number: arithmetic mean over the scenarios of the group.\ngPLS: valid components only. Scenarios share donors and sites, so they are not independent replicates.")
  save2(file.path(SB, "FigS7_bmmc_accuracy_by_scenario_class"), p7, 17, 6.4, bg = "white")
}
writeLines(written, sprintf("report/final_v131/figures_written_%s.txt", paste(what, collapse = "_")))
cat(length(written), "files written\n")
