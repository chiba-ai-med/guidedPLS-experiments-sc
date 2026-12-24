# =============================================================================
# [Trial, not adopted] Fig. S6a with the UMAP distance changed from cosine to
# Euclidean, for all four methods. Nothing else changes: same embedding files,
# same numeric columns as they are (no scaling, no L2 normalisation, no PCA, no
# subsampling), same n_neighbors / min_dist / seed / threads, same colours.
#
# The Euclidean coordinates are ALWAYS computed here with uwot::umap. The cosine
# coordinates of the current figure (figS6_umap_coords.csv) are only read, as
# the control, and are matched to cells by cell ID.
#
# Usage: Rscript src/figS6_euclidean.R [check] [umap] [verify_cosine] [plot]   (default: check umap plot)
#   check          input checks only
#   umap           compute the Euclidean UMAP of the four methods and save the coordinates
#   verify_cosine  recompute the cosine UMAP into the trial directory and compare with the kept control (optional)
#   plot           draw the trial figures from the saved Euclidean coordinates and the cosine control
#   scores         gPLS only, no UMAP: the two valid components plotted directly (raw, and standardised within modality)
# Outputs: output/final_v131/Organogenesis/figS6_umap_coords_euclidean.csv,
#          plot/Figures/supplementary/Organogenesis/euclidean_trial/, report/final_v131/figS6_euclidean_trial/
# =============================================================================
suppressPackageStartupMessages({ library(uwot); library(ggplot2); library(dplyr); library(RColorBrewer); library(patchwork); library(cowplot) })

S6E_METHODS <- c("gPLS", "Seurat", "Harmony", "Scanorama")
S6E_EMB <- c(gPLS = "output/final_v131/Organogenesis/guidedpls/stage/embeddings.csv", Seurat = "output/Organogenesis/comparison/seurat/embeddings.csv",
             Harmony = "output/Organogenesis/comparison/harmony/embeddings.csv", Scanorama = "output/Organogenesis/comparison/scanorama/embeddings.csv")
S6E_DIMS <- c(gPLS = 2L, Seurat = 30L, Harmony = 30L, Scanorama = 100L)
S6E_COSINE <- "output/final_v131/Organogenesis/figS6_umap_coords.csv"            # control, read only
S6E_COORD <- "output/final_v131/Organogenesis/figS6_umap_coords_euclidean.csv"
S6E_FIG <- "plot/Figures/supplementary/Organogenesis/euclidean_trial"
S6E_REP <- "report/final_v131/figS6_euclidean_trial"
S6E_ARGS <- list(n_neighbors = 30, min_dist = 0.3, n_threads = 4)                # as in run_umap() of src/final_figures.R
S6E_SEED <- 42L

# The numeric matrix given to UMAP: every column except the three label columns, unchanged.
s6e_read_embedding <- function(path) {
  d <- read.csv(path, stringsAsFactors = FALSE)
  stopifnot(all(c("cell_id", "modality") %in% colnames(d)), !anyNA(d$cell_id), !anyDuplicated(d$cell_id))
  cols <- setdiff(colnames(d), c("cell_id", "modality", "celltype"))
  emb <- as.matrix(d[, cols, drop = FALSE]); stopifnot(is.numeric(emb), all(is.finite(emb)))
  list(d = d, emb = emb, cols = cols)
}

# One UMAP run. There is no cache argument: this function cannot return stored coordinates.
s6e_umap <- function(emb, metric, log = NULL, label = "") {
  metric <- match.arg(metric, c("euclidean", "cosine"))
  args <- c(list(X = emb), S6E_ARGS, list(metric = metric))
  set.seed(S6E_SEED); t0 <- Sys.time(); um <- do.call(uwot::umap, args)
  stopifnot(is.matrix(um), nrow(um) == nrow(emb), ncol(um) == 2, all(is.finite(um)))
  if (!is.null(log)) cat(sprintf("%s | %s | set.seed(%d); uwot::umap(emb [%d x %d], n_neighbors = %g, min_dist = %g, metric = \"%s\", n_threads = %g) | %.1f s | new run\n",
                                 format(t0, "%Y-%m-%d %H:%M:%S"), label, S6E_SEED, nrow(emb), ncol(emb), S6E_ARGS$n_neighbors, S6E_ARGS$min_dist, metric, S6E_ARGS$n_threads,
                                 as.numeric(difftime(Sys.time(), t0, units = "secs"))), file = log, append = TRUE)
  um
}

# UMAP of every embedding file with one metric; coordinates written to `out` (never the cosine control file).
s6e_compute <- function(emb_paths, out, metric, log = NULL) {
  stopifnot(normalizePath(out, mustWork = FALSE) != normalizePath(S6E_COSINE, mustWork = FALSE), basename(out) != basename(S6E_COSINE))
  res <- lapply(names(emb_paths), function(m) {
    r <- s6e_read_embedding(emb_paths[[m]]); um <- s6e_umap(r$emb, metric, log, sprintf("%s (%s)", m, emb_paths[[m]]))
    data.frame(method = m, cell_id = r$d$cell_id, UMAP1 = um[, 1], UMAP2 = um[, 2])
  })
  res <- bind_rows(res); dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE); write.csv(res, out, row.names = FALSE)
  invisible(res)
}

# Coordinates of one method in the row order of `ids`, matched by cell ID (never by position).
s6e_by_id <- function(coords, method, ids) {
  c0 <- coords[coords$method == method, ]; stopifnot(!anyDuplicated(c0$cell_id), setequal(c0$cell_id, ids))
  c0[match(ids, c0$cell_id), c("UMAP1", "UMAP2")]
}

s6e_check_inputs <- function() {
  rna <- read.csv("output/Organogenesis/preprocess/rna_metadata.csv", stringsAsFactors = FALSE); atac <- read.csv("output/Organogenesis/preprocess/atac_metadata.csv", stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(rna$cell_id), !anyDuplicated(atac$cell_id), !length(intersect(rna$cell_id, atac$cell_id)))
  ref <- NULL
  chk <- lapply(S6E_METHODS, function(m) {
    r <- s6e_read_embedding(S6E_EMB[[m]]); d <- r$d
    if (is.null(ref)) ref <<- d$cell_id
    in_rna <- d$cell_id %in% rna$cell_id; in_atac <- d$cell_id %in% atac$cell_id
    data.frame(method = m, embedding = S6E_EMB[[m]], n_cells = nrow(d), n_dims_used = ncol(r$emb), n_rna = sum(d$modality == "RNA"), n_atac = sum(d$modality == "ATAC"),
               duplicated_ids = anyDuplicated(d$cell_id) > 0, modality_matches_metadata = all(in_rna == (d$modality == "RNA")) && all(in_atac == (d$modality == "ATAC")),
               same_cell_set_as_metadata = setequal(d$cell_id, c(rna$cell_id, atac$cell_id)), same_cell_set_as_gPLS = setequal(d$cell_id, ref),
               same_row_order_as_gPLS = identical(d$cell_id, ref), all_finite = all(is.finite(r$emb)), columns_used = paste(range(r$cols), collapse = " .. "))
  })
  chk <- bind_rows(chk)
  stopifnot(chk$n_cells == 19977, chk$n_rna == 10000, chk$n_atac == 9977, chk$n_dims_used == S6E_DIMS[chk$method], !chk$duplicated_ids,
            chk$modality_matches_metadata, chk$same_cell_set_as_metadata, chk$same_cell_set_as_gPLS, chk$all_finite)
  g <- s6e_read_embedding(S6E_EMB[["gPLS"]]); stopifnot(identical(g$cols, c("gPLS_1", "gPLS_2")))       # the two valid components, raw scores
  chk
}

# ----------------------------------------------------------------------------- plotting
s6e_plot <- function() {
  # styles and helpers of the current figures: only the top-level assignments of src/final_figures.R are evaluated (no figure is drawn by this)
  env <- new.env(parent = globalenv())
  for (x in parse("src/final_figures.R")) if (is.call(x) && identical(x[[1]], as.name("<-")) && !as.character(x[[2]]) %in% c("what", "run_umap")) eval(x, env)
  attach(env, name = "final_figures_defs", warn.conflicts = FALSE); on.exit(detach("final_figures_defs"))
  source("src/org_germ_layer.R"); gl_map <- load_germ_layer_map()
  dir.create(S6E_FIG, recursive = TRUE, showWarnings = FALSE)
  t6 <- read.csv(file.path(TB, "figS6_organogenesis_methods.csv"), stringsAsFactors = FALSE)
  stopifnot(identical(t6$method, S6E_METHODS), sprintf("%.3f", t6$germ_layer_accuracy) == c("0.417", "0.862", "0.729", "0.704"), t6$n_components[1] == 2)
  t6$method <- factor(t6$method, levels = S6E_METHODS); t6$mark <- c("", "\u2021", "\u2021", "\u2021")
  rna <- read.csv("output/Organogenesis/preprocess/rna_metadata.csv", stringsAsFactors = FALSE); atac <- read.csv("output/Organogenesis/preprocess/atac_metadata.csv", stringsAsFactors = FALSE)
  rna$germ_layer_table <- map_germ_layer(rna$celltype, gl_map); stopifnot(!anyNA(atac$Germ.layer), all(atac$Germ.layer %in% ORG_GERM_LAYER_CLASSES))
  euc <- read.csv(S6E_COORD, stringsAsFactors = FALSE); cos <- read.csv(S6E_COSINE, stringsAsFactors = FALSE)
  A <- bind_rows(lapply(S6E_METHODS, function(m) {
    d <- read.csv(S6E_EMB[[m]], stringsAsFactors = FALSE)[, c("cell_id", "modality")]           # row order of the embedding file = drawing order, as in the current figure
    rid <- match(d$cell_id, rna$cell_id); aid <- match(d$cell_id, atac$cell_id); stopifnot(xor(is.na(rid), is.na(aid)))
    meta <- data.frame(cell_id = d$cell_id, method = m, modality = d$modality, stage = ifelse(!is.na(rid), rna$Stage[rid], atac$Stage[aid]),
                       germ_layer = ifelse(!is.na(rid), rna$germ_layer_table[rid], atac$Germ.layer[aid]))
    bind_rows(cbind(meta, s6e_by_id(cos, m, d$cell_id), distance = "Cosine"), cbind(meta, s6e_by_id(euc, m, d$cell_id), distance = "Euclidean"))
  }))
  stopifnot(nrow(A) == 2 * 4 * 19977, all(is.finite(A$UMAP1)), all(is.finite(A$UMAP2)))
  A$method <- factor(A$method, levels = S6E_METHODS)
  st_pal <- c("E8.5" = "#FEB24C", "E9.5" = "#F03B20", "E10.5" = "#FFEDA0"); stopifnot(setequal(unique(A$stage), names(st_pal)), identical(unname(st_pal[c("E10.5", "E8.5", "E9.5")]), brewer.pal(3, "YlOrRd")))
  A$stage <- factor(A$stage, levels = names(st_pal))
  gl_pal <- setNames(brewer.pal(6, "Dark2"), c(ORG_GERM_LAYER_CLASSES, "Unknown")); stopifnot(all(A$germ_layer %in% names(gl_pal)))
  E <- A[A$distance == "Euclidean", ]
  row <- function(D, col, pal) ggplot(D, aes(UMAP1, UMAP2, colour = .data[[col]])) + geom_point(size = 0.3, alpha = 0.55) + facet_wrap(~method, nrow = 1, scales = "free") + scale_colour_manual(values = pal) + umap_theme

  # 1. replacement panel, same layout and size as FigS6_organogenesis_method_umap
  save2(file.path(S6E_FIG, "FigS6a_euclidean"), (row(E, "modality", mod_pal) / row(E, "stage", st_pal) / row(E, "germ_layer", gl_pal)) & theme(plot.background = TR), 6 * 4, 16, raster_pdf = TRUE)

  # 2. composite with only panel a replaced (panel b, labels, legends and footnote as in the current composite)
  p_acc <- mk_bar(t6, "germ_layer_accuracy", "Germ-layer accuracy", function(v) sprintf("%.3f", v)); p_time <- mk_bar(t6, "wall_s", "Wall time (s)", fmt_s, "mark")
  p_mem <- mk_bar(t6, "peak_memory_gb", "Peak memory (GB)", function(v) sprintf("%.1f GB", v), "mark")
  strip <- theme(strip.text = element_text(size = 26, face = "bold", margin = margin(b = 8)))
  ra <- function(D, col, pal, name, first = FALSE) row(D, col, pal) + (if (first) strip else theme()) + scale_colour_manual(values = pal, name = name) + guides(colour = guide_legend(override.aes = list(size = 6, alpha = 1), ncol = 1)) +
    theme(legend.position = "right", legend.text = element_text(size = 18), legend.title = element_text(size = 20, face = "bold"), legend.justification = "left")
  xa <- theme(axis.text.x = element_text(size = 26, angle = 30, hjust = 1, colour = "black"), axis.title.y = element_text(size = 30), plot.margin = margin(t = 10, r = 20, b = 10, l = 20))
  comp <- tag(wrap_elements(full = ra(E, "modality", mod_pal, "Modality", TRUE) / ra(E, "stage", st_pal, "Stage (guide)") / ra(E, "germ_layer", gl_pal, "Germ layer")), "a") /
          tag(wrap_elements(full = (p_acc + xa) | (p_time + xa) | (p_mem + xa)), "b") + plot_layout(heights = c(3.1, 1)) +
          plot_annotation(caption = sprintf("gPLS: guide = stage, %d valid components of %d. Germ layer of an RNA cell type: group table of the RNA atlas (2 of 67 types unresolved = Unknown, counted as errors); all %s ATAC cells scored.\nTime and memory (different intervals, not a speed ranking): gPLS = from the prepared matrices to the written output, median of 3 runs;  \u2021 from the preprocessed objects to the written output, one earlier run.",
                                            t6$n_components[1], 3L, formatC(t6$denominator[1], big.mark = ",")), theme = theme(plot.caption = element_text(size = 20, hjust = 0, margin = margin(t = 30))))
  save2(file.path(S6E_FIG, "FigS6_composite_euclidean"), comp, 28, 28, raster_pdf = TRUE, bg = "white")

  # 3. cosine (top) against Euclidean (bottom), one file per colouring
  cmp <- function(col, pal, name, file) {
    rr <- function(dist, first) row(A[A$distance == dist, ], col, pal) + (if (first) strip else theme()) + labs(y = dist) + scale_colour_manual(values = pal, name = name) +
      guides(colour = guide_legend(override.aes = list(size = 6, alpha = 1), ncol = 1)) +
      theme(axis.title.y = element_text(size = 26, face = "bold", angle = 90, margin = margin(r = 12)), legend.position = "right", legend.text = element_text(size = 18), legend.title = element_text(size = 20, face = "bold"))
    p <- rr("Cosine", TRUE) / rr("Euclidean", FALSE) + plot_layout(guides = "collect") +
      plot_annotation(title = sprintf("Fig. S6a, UMAP distance: cosine (current figure) and Euclidean (trial); colour = %s", name),
                      caption = "Same embeddings and the same UMAP settings in both rows (uwot, 30 neighbours, min_dist 0.3, seed 42); only the distance differs. gPLS: 2 valid components.",
                      theme = theme(plot.title = element_text(size = 24, face = "bold", margin = margin(b = 14)), plot.caption = element_text(size = 16, hjust = 0, margin = margin(t = 14)), plot.margin = margin(14, 14, 14, 14)))
    save2(file.path(S6E_FIG, file), p, 6 * 4 + 3.5, 12, raster_pdf = TRUE, bg = "white")
  }
  cmp("modality", mod_pal, "Modality", "FigS6_compare_modality"); cmp("stage", st_pal, "Stage (guide)", "FigS6_compare_stage"); cmp("germ_layer", gl_pal, "Germ layer", "FigS6_compare_germ_layer")
  cat("written:\n", paste0("  ", get("written", env), "\n"), sep = "")
}

# ----------------------------------------------------------------------------- gPLS without UMAP
# The two valid gPLS components drawn directly: raw scores (top) and scores standardised within each modality
# (bottom; the input of the kNN prediction). No UMAP and no new computation besides the per-modality z-score.
s6e_scores <- function() {
  env <- new.env(parent = globalenv())
  for (x in parse("src/final_figures.R")) if (is.call(x) && identical(x[[1]], as.name("<-")) && !as.character(x[[2]]) %in% c("what", "run_umap")) eval(x, env)
  attach(env, name = "final_figures_defs", warn.conflicts = FALSE); on.exit(detach("final_figures_defs"))
  source("src/org_germ_layer.R"); gl_map <- load_germ_layer_map(); dir.create(S6E_FIG, recursive = TRUE, showWarnings = FALSE)
  rna <- read.csv("output/Organogenesis/preprocess/rna_metadata.csv", stringsAsFactors = FALSE); atac <- read.csv("output/Organogenesis/preprocess/atac_metadata.csv", stringsAsFactors = FALSE)
  rna$germ_layer_table <- map_germ_layer(rna$celltype, gl_map)
  r <- s6e_read_embedding(S6E_EMB[["gPLS"]]); d <- r$d; stopifnot(identical(r$cols, c("gPLS_1", "gPLS_2")))
  rid <- match(d$cell_id, rna$cell_id); aid <- match(d$cell_id, atac$cell_id); stopifnot(xor(is.na(rid), is.na(aid)))
  z <- r$emb; for (mo in c("RNA", "ATAC")) z[d$modality == mo, ] <- apply(r$emb[d$modality == mo, ], 2, scale)
  st_pal <- c("E8.5" = "#FEB24C", "E9.5" = "#F03B20", "E10.5" = "#FFEDA0"); gl_pal <- setNames(brewer.pal(6, "Dark2"), c(ORG_GERM_LAYER_CLASSES, "Unknown"))
  meta <- data.frame(Modality = d$modality, Stage = factor(ifelse(!is.na(rid), rna$Stage[rid], atac$Stage[aid]), levels = names(st_pal)),
                     Germ = ifelse(!is.na(rid), rna$germ_layer_table[rid], atac$Germ.layer[aid]))
  lv <- c("Raw scores", "Standardised within modality (kNN input)")
  B <- bind_rows(cbind(meta, C1 = r$emb[, 1], C2 = r$emb[, 2], kind = lv[1]), cbind(meta, C1 = z[, 1], C2 = z[, 2], kind = lv[2])); B$kind <- factor(B$kind, levels = lv)
  pn <- function(col, pal, name) ggplot(B, aes(C1, C2, colour = .data[[col]])) + geom_point(size = 0.3, alpha = 0.55) + facet_wrap(~kind, ncol = 1, scales = "free") +
    scale_colour_manual(values = pal, name = name) + guides(colour = guide_legend(override.aes = list(size = 6, alpha = 1), ncol = 1)) + labs(x = "gPLS component 1", y = "gPLS component 2") +
    theme_bw(base_size = 20) + theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 18, face = "bold"), strip.background = element_blank(), legend.position = "bottom", legend.direction = "vertical",
                                    legend.title = element_text(face = "bold"))
  p <- (pn("Modality", mod_pal, "Modality") | pn("Stage", st_pal, "Stage (guide)") | pn("Germ", gl_pal, "Germ layer")) +
    plot_annotation(title = "Fig. S6a, gPLS column without UMAP: the two valid components plotted directly", theme = theme(plot.title = element_text(size = 24, face = "bold")))
  save2(file.path(S6E_FIG, "FigS6_gpls_scores_direct"), p, 24, 18, raster_pdf = TRUE, bg = "white")
  cat("written:\n", paste0("  ", get("written", env), "\n"), sep = "")
}

# ----------------------------------------------------------------------------- main
if (sys.nframe() == 0) {
  what <- commandArgs(trailingOnly = TRUE); if (!length(what)) what <- c("check", "umap", "plot")
  stopifnot(all(what %in% c("check", "umap", "verify_cosine", "plot", "scores")))
  dir.create(S6E_REP, recursive = TRUE, showWarnings = FALSE)
  if (any(c("check", "umap") %in% what)) { chk <- s6e_check_inputs(); write.csv(chk, file.path(S6E_REP, "inputs_check.csv"), row.names = FALSE); print(chk[, 1:8]) }
  if ("umap" %in% what) {
    log <- file.path(S6E_REP, "umap_calls.log")
    cat(sprintf("# %s, uwot %s; Euclidean UMAP for Fig. S6a (trial). The cosine control %s is not read in this step.\n", R.version.string, packageVersion("uwot"), S6E_COSINE), file = log)
    euc <- s6e_compute(S6E_EMB[S6E_METHODS], S6E_COORD, "euclidean", log)
    cos <- read.csv(S6E_COSINE, stringsAsFactors = FALSE)                           # read only now, to make sure nothing was copied from it
    cc <- bind_rows(lapply(S6E_METHODS, function(m) {
      e <- euc[euc$method == m, ]; k <- s6e_by_id(cos, m, e$cell_id)
      data.frame(method = m, n_rows = nrow(e), n_cols = 2L, all_finite = all(is.finite(as.matrix(e[, c("UMAP1", "UMAP2")]))), unique_ids = !anyDuplicated(e$cell_id),
                 identical_to_cosine = isTRUE(all.equal(as.matrix(e[, c("UMAP1", "UMAP2")]), as.matrix(k), check.attributes = FALSE)),
                 share_of_cells_with_same_coordinates = mean(abs(e$UMAP1 - k$UMAP1) < 1e-6 & abs(e$UMAP2 - k$UMAP2) < 1e-6))
    }))
    stopifnot(cc$n_rows == 19977, cc$all_finite, cc$unique_ids, !cc$identical_to_cosine, cc$share_of_cells_with_same_coordinates < 0.01)
    write.csv(cc, file.path(S6E_REP, "euclidean_coords_check.csv"), row.names = FALSE); print(cc)
  }
  if ("verify_cosine" %in% what) {      # optional: is the kept cosine control what the current inputs and settings give?
    out <- "output/final_v131/Organogenesis/euclidean_trial/figS6_umap_coords_cosine_recomputed.csv"
    log <- file.path(S6E_REP, "umap_calls_cosine_recomputed.log"); cat("# cosine recomputed for comparison with the kept control only; not used in any figure\n", file = log)
    rec <- s6e_compute(S6E_EMB[S6E_METHODS], out, "cosine", log); cos <- read.csv(S6E_COSINE, stringsAsFactors = FALSE)
    vv <- bind_rows(lapply(S6E_METHODS, function(m) { e <- rec[rec$method == m, ]; k <- s6e_by_id(cos, m, e$cell_id)
      data.frame(method = m, max_abs_difference = max(abs(as.matrix(e[, c("UMAP1", "UMAP2")]) - as.matrix(k)))) }))
    write.csv(vv, file.path(S6E_REP, "cosine_control_recomputed_check.csv"), row.names = FALSE); print(vv)
  }
  if ("plot" %in% what) s6e_plot()
  if ("scores" %in% what) s6e_scores()
}
