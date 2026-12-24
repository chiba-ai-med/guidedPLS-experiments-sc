# Figure Index — guidedPLS-experiments-sc

## Current figures for the revision (2026-12-22) — use these

Numbering of the revised manuscript: **PBMC = Fig. 4, Organogenesis = Fig. S6, BMMC = Fig. S7** (the files named `Fig3*` below belong to what is now Fig. 4). guided-PLS uses the valid components only (PBMC 4 of 5, Organogenesis 2 of 3), guidedPLS 1.3.1. Every file exists as 300 dpi PNG and PDF. Values, sources, measurement conditions and replacement text: `docs/final_revision_v131.md`; source tables: `report/final_v131/tables/`; script: `src/final_figures.R`.

| File (`.png` / `.pdf`) | Figure | Content |
|---|---|---|
| `main/Fig4a_pbmc_method_umap` | 4a | UMAP, 3 rows (modality / coarse-grained cell type = guide / cell type) × 5 methods (gPLS, Seurat, Harmony, Scanorama, Pamona). Points only, transparent |
| `main/Fig4b_pbmc_method_accuracy` | 4b | Label transfer accuracy: gPLS 0.644, Seurat 0.867, Harmony 0.317, Scanorama 0.476, Pamona 0.679 |
| `main/Fig4b_pbmc_method_time` | 4b | Wall time: gPLS 47 s, Seurat 97 s ‡, Harmony 61 s ‡, Scanorama 85 s ‡, Pamona 1,595 s † |
| `main/Fig4b_pbmc_method_memory` | 4b | Peak memory: gPLS 2.8 GB, Seurat 7.7 ‡, Harmony 8.3 ‡, Scanorama 5.7 ‡, Pamona 19.8 GB † |
| `main/Fig4_method_legend` | 4 | Method colours with the label-transfer rule of each method and the meaning of ‡ / † |
| `main/Fig4_umap_legend_{modality,coarse_celltype,celltype}` | 4a | UMAP legends |
| `main/Fig4_pbmc_composite` | 4 | All panels assembled with panel letters and method names (for checking / as a draft) |
| `supplementary/PBMC/FigS3_pbmc_alluvial_{gpls,pamona}` | S3 | Label flow for the two methods whose predictions are new (gPLS valid components; Pamona). Seurat / Harmony / Scanorama: unchanged, in the existing ZIP |
| `supplementary/PBMC/FigS4_pbmc_confusion_{gpls,pamona}` | S4 | Confusion matrices, same two methods |
| `supplementary/PBMC/FigS5_pbmc_per_class_f1_heatmap` | S5 | Per-cell-type F1, 5 methods × 11 cell types |
| `supplementary/Organogenesis/FigS6_organogenesis_method_umap` | (earlier version, kept) | Four methods, gPLS as a cosine UMAP. Not redrawn since 2026-12-24; not for the manuscript |
| `supplementary/Organogenesis/FigS6_organogenesis_method_umap_gpls_as_scores` | S6a | 3 rows (modality / stage = guide / germ layer) × 5 methods (gPLS, Seurat, Harmony, Scanorama, Pamona). gPLS column: its two valid scores, standardised within modality, plotted directly (no UMAP). Other columns: cosine UMAP |
| `supplementary/Organogenesis/FigS6_organogenesis_method_{accuracy,time,memory}` | S6b | Germ-layer accuracy gPLS 0.417, Seurat 0.862, Harmony 0.729, Scanorama 0.704, Pamona 0.441 (fixed cell type → germ layer table; all 9,977 ATAC cells). Time 34 s, 89 s ‡, 59 s ‡, 87 s ‡, 1,146 s †; memory 2.2, 8.3 ‡, 7.4 ‡, 6.5 ‡, 19.7 GB † |
| `supplementary/Organogenesis/FigS6_organogenesis_per_class_f1_heatmap` | S6 (separate file; not part of panel b and not in the composite) | Per-germ-layer F1, 5 germ layers × 5 methods |
| `supplementary/Organogenesis/FigS6_organogenesis_{method_legend,umap_legend_*,composite,composite_preview}` | S6 | Legends and assembled figure (five methods; `composite_preview` is a light PNG). The composite contains a (3 × 5 panels; under each method name what the axes are) and b (accuracy, time, memory) only. Stage legend in developmental order |
| `supplementary/BMMC/FigS7_bmmc_accuracy_by_scenario_class` | S7 | BMMC, RNA→ATAC accuracy of 8 methods in the 5 groups (same cells 11, same donor same site 11, same donor other site 8, other donor same site 20, other donor other site 20 scenarios); points = scenarios, bar = mean |

Fig. S6 has five methods since 2026-12-24 (Pamona with the stage as prior; gPLS column shown as scores). These files are newer than the archived release `paper-r1`.

‡ whole job, one earlier run (2026-06-01), not re-measured. † embedding step only, one run. gPLS: whole job, median of 3 runs, 1 thread.

**Old versions (kept, not for the revised manuscript):** everything listed below — `Fig3A/Fig3B*` and `SuppFigS6_*` (guidedPLS v1.2.0, all components: gPLS 0.616 / 0.271), the `*_v1.3.1*` panels (1.3.1 but all components: gPLS 0.610 / 0.280; BMMC as a median over 70 jobs, 0.515), `Fig3A_pbmc_pamona_umap.png`, and the gPLS panels inside `SuppFigS3/S4*.zip` and `SuppFigS5*.png`. `SuppFig_pbmc_pamona_umap.png` is the 3,000-nuclei run; `SuppFig_pbmc_pamona_umap_full.png` (prior / no prior, all nuclei) is still current.

Figures contributing to **Fig. 3** of the guided-PLS manuscript and to the four supplementary figures (**S3**, **S4**, **S5**, **S6**) sourced from this repository.

**Important conventions used throughout this repo:**

- **Guide Z** is `broad_lineage` (T / B / NK / Myeloid / Other) for PBMC, or one of `{stage, germlayer, stage_germlayer}` for Organogenesis — defined in `config/config.yaml`.
- For PBMC, the broad lineage label is referred to as "**coarse-grained cell type**" in figure annotations, since PBMC is not a developmental dataset; the underlying column is the same one Snakemake calls `germ_layer` internally.
- **Evaluation label** is `celltype`. For PBMC ~11 categories; for Organogenesis 41.
- **Cell type is NEVER used as a guide / training input for guided-PLS.** It is only used post-hoc to score alignment quality.

## Main Figures (`plot/Figures/main/`)

All main files are **transparent-background PNGs** with axes / frames / titles / x-axis labels stripped, designed to be composited in Illustrator / Inkscape. Bar plots use the **RColorBrewer Dark2** palette mapped consistently to methods. **No legend is embedded in any data panel** — colour → category mappings are saved as separate standalone PNG files.

### Data panels (PBMC)
| File | Panel | What it shows |
|---|---|---|
| `Fig3A_pbmc_method_umap.png` | A | PBMC per-method UMAP, faceted by method, 3 rows: top = modality, middle = coarse-grained cell type (the guide Z), bottom = (fine) cell type. Data points only on transparent background. Shows that Seurat spatially mixes RNA + ATAC (top); gPLS / Harmony / Scanorama leave them visually separated; gPLS still organizes cells by coarse cell type (middle) and recovers fine-celltype structure (bottom). Column order left→right: **gPLS, Seurat, Harmony, Scanorama**. |
| `Fig3B_pbmc_method_accuracy.png` | B1 | PBMC kNN cell-type accuracy per method (Dark2, no x-axis labels, no title). |
| `Fig3B_pbmc_method_time.png` | B2 | PBMC wall time per method (Snakemake `benchmark:` measurement, guidedPLS v1.2.0 sparse path). |
| `Fig3B_pbmc_method_memory.png` | B3 | PBMC peak memory (max_rss) per method. gPLS is the lowest of the four methods after v1.2.0. |

### Standalone legends (composite once into the assembled figure)
| File | What it shows | Layout |
|---|---|---|
| `Fig3_method_legend.png` | Method colour mapping (Dark2): gPLS / Seurat / Harmony / Scanorama | 2 × 2 grid |
| `Fig3_umap_legend_modality.png` | Fig 3A top-row colours: RNA vs ATAC | vertical |
| `Fig3_umap_legend_coarse_celltype.png` | Fig 3A middle-row colours: T / B / NK / Myeloid / Other | vertical |
| `Fig3_umap_legend_celltype.png` | Fig 3A bottom-row colours: 11 PBMC fine cell types | vertical |

## Supplementary Figures

Organized by dataset. Only the figures selected for the manuscript (S3–S6) are kept; all other auxiliary panels generated by the workflow are pruned to keep the directory aligned with the published Supplementary.

### `plot/Figures/supplementary/PBMC/`
| File | Supp ID | Content |
|---|---|---|
| `SuppFigS3_pbmc_alluvial.zip` | **S3** | Label-flow (alluvial) plots for the PBMC single-cell integration, one PNG per method (gPLS, Seurat, Harmony, Scanorama). Bundled as a single ZIP to keep the supplementary asset count manageable; unzip to obtain four standalone PNGs `SuppFigS3_pbmc_alluvial_{gpls,seurat,harmony,scanorama}.png`. |
| `SuppFigS4_pbmc_confusion.zip` | **S4** | Confusion matrices for fine-grained cell-type recovery on PBMC, one PNG per method (gPLS, Seurat, Harmony, Scanorama). Bundled in the same way: unzip to get `SuppFigS4_pbmc_confusion_{gpls,seurat,harmony,scanorama}.png`. |
| `SuppFigS5_pbmc_per_class_f1_heatmap.png` | **S5** | Per-cell-type F1-score heatmap on PBMC. Methods (4) × cell types (11). Allows direct reading of where each method succeeds / fails per cell type, including the sub-broad differentiation gPLS retains within each coarse-grained cell type. |

### `plot/Figures/supplementary/Organogenesis/` — Fig 4-equivalent panel set
S6 is delivered as the **complete set of panels for a Fig 4-style Organogenesis figure** in the **stage → germ-layer** framing: gPLS is trained with stage (3 categories: E8.5 / E9.5 / E10.5) as the guide Z, and germ layer (6 categories: Mesoderm, Neuroectoderm, Surface ectoderm, ExE embryo, Endoderm, NA) is the held-out evaluation label. The previous 41-class cell-type evaluation was dropped because (i) the granularity exceeded what any of the methods could resolve at this scale (gPLS reached only ~0.16 acc, baselines mid-30s–40s) and (ii) using germ layer as eval matches the gPLS philosophy of "broad guide → broad eval" cleanly. The germ-layer numbers were obtained without re-training any method — predicted cell types from the existing pipeline outputs are mapped to germ layers via the mode of the celltype → germ_layer table from the RNA metadata, then re-scored against the true germ_layer column of the ATAC metadata.

Only the clean **gPLS_stage** condition is included; gPLS_germlayer and gPLS_stage_germlayer would leak the eval label into the guide. Column order in the UMAP and bar plots is **gPLS, Seurat, Harmony, Scanorama** (left → right), same grammar as Fig 3 (PBMC).

| File | Role | Content |
|---|---|---|
| `SuppFigS6_organogenesis_method_umap.png` | data panel | Per-method UMAP, 3 rows (modality / stage / germ layer) × 4 columns, axis-/title-stripped, transparent background. Stage row shows the guide Z; germ layer row shows the evaluation axis. |
| `SuppFigS6_organogenesis_method_accuracy.png` | data panel | Germ-layer accuracy per method (Dark2, no x-axis labels, no title). |
| `SuppFigS6_organogenesis_method_time.png` | data panel | Wall time per method (Snakemake `benchmark:` measurement). |
| `SuppFigS6_organogenesis_method_memory.png` | data panel | Peak memory (`max_rss`) per method — gPLS is the lowest on Organogenesis too (5.2 GB), beating Scanorama (6.5), Harmony (7.4), Seurat (8.3). |
| `SuppFigS6_organogenesis_per_class_f1_heatmap.png` | data panel | Per-germ-layer F1 heatmap (6 germ layers × 4 methods). |
| `SuppFigS6_organogenesis_method_legend.png` | standalone legend | Method colour mapping (Dark2, 4 methods), 2 × 2 grid. |
| `SuppFigS6_organogenesis_umap_legend_modality.png` | standalone legend | UMAP row 1 colours: RNA vs ATAC. |
| `SuppFigS6_organogenesis_umap_legend_stage.png` | standalone legend | UMAP row 2 colours: developmental stage (E8.5 / E9.5 / E10.5). |
| `SuppFigS6_organogenesis_umap_legend_germlayer.png` | standalone legend | UMAP row 3 colours: germ layer. |

Headline numbers (germ-layer accuracy / wall time / peak memory):
gPLS = 0.271 / 137 s / 5.22 GB, Seurat = 0.482 / 89 s / 8.25 GB,
Harmony = 0.226 / 59 s / 7.43 GB, Scanorama = 0.296 / 87 s / 6.45 GB.
gPLS beats Harmony on accuracy, loses to Seurat / Scanorama, and is the most memory-efficient of the four.

[2026-12-22: the three sentences above describe the old `SuppFigS6_*` files (v1.2.0, all components, incomplete germ-layer table) and do not hold for the current Fig. S6: with the fixed table gPLS (0.417) is the least accurate of the four methods (Seurat 0.862, Harmony 0.729, Scanorama 0.704). Time and memory were measured over different intervals and are not ranked.]

The germ-layer-eval re-scoring is produced by `src/build_org_fig4.R`, which reads the existing predictions / embeddings / benchmarks from `output/Organogenesis/` without re-running any method.

## Compute panels with guidedPLS 1.3.1 (added 2026-12-22)

Time and memory panels redrawn with gPLS = guidedPLS 1.3.1 (QR solver). Same style and method order as the existing panels (gPLS, Seurat, Harmony, Scanorama; Dark2). **The existing v1.2.0 panels are kept unchanged**; these are separate `_v1.3.1` files. Script: `src/v131_plot_resources.R`; plotted values: `report/v1.3.1/figures/resource_values.csv`.

| File | Use | Content |
|---|---|---|
| `main/Fig3B_pbmc_method_time_v1.3.1.png` | main (replaces B2) | PBMC wall time: gPLS 49 s, Seurat 97 s, Harmony 61 s, Scanorama 85 s |
| `main/Fig3B_pbmc_method_memory_v1.3.1.png` | main (replaces B3) | PBMC peak memory: gPLS 2.8 GB, Seurat 7.7, Harmony 8.3, Scanorama 5.7 |
| `supplementary/Organogenesis/SuppFigS6_organogenesis_method_time_v1.3.1.png` | supplementary | Organogenesis wall time: gPLS 35 s, Seurat 89 s, Harmony 59 s, Scanorama 87 s |
| `supplementary/Organogenesis/SuppFigS6_organogenesis_method_memory_v1.3.1.png` | supplementary | Organogenesis peak memory: gPLS 2.2 GB, Seurat 8.3, Harmony 7.4, Scanorama 6.5 |
| `supplementary/BMMC/SuppFig_bmmc_method_time_v1.3.1.png` | supplementary (no number assigned yet) | BMMC wall time, median of 70 revision jobs: gPLS 2.3 s, Seurat 24 s, Harmony 18 s, Scanorama 31 s |
| `supplementary/BMMC/SuppFig_bmmc_method_memory_v1.3.1.png` | supplementary | BMMC peak memory, median of 70 jobs: gPLS 0.31 GB, Seurat 1.25, Harmony 1.20, Scanorama 1.06 |
| `main/Fig3B_pbmc_method_accuracy_v1.3.1.png` | main (replaces B1) | PBMC cell-type kNN accuracy: gPLS 0.610 (v1.2.0: 0.616), Seurat 0.867, Harmony 0.317, Scanorama 0.476 |
| `supplementary/Organogenesis/SuppFigS6_organogenesis_method_accuracy_v1.3.1.png` | supplementary | Organogenesis germ-layer accuracy (gPLS guide = stage, rule of `src/build_org_fig4.R`): gPLS 0.280 (v1.2.0: 0.271), Seurat 0.482, Harmony 0.226, Scanorama 0.296 |
| `supplementary/BMMC/SuppFig_bmmc_method_accuracy_v1.3.1.png` | supplementary | BMMC kNN accuracy (RNA labels → ATAC cells, k = 11, guide g6), median of the same 70 jobs: gPLS 0.515, Seurat 0.665, Harmony 0.499, Scanorama 0.464 |

How the values were measured:

- BMMC accuracy: `report/v1.3.1/revision/tables/all_metrics.csv` (`rna2atac_acc`). The 70 jobs mix all scenario classes (same cells, same donor, cross-site, cross-donor), where gPLS ranges from about 0.64 (same library) to 0.39 (other donor and site); the guide-only baseline is not shown. gPLS is the all-component 1.3.1 QR value (non-null components only: median 0.509).

- PBMC / Organogenesis gPLS: the unmodified `src/run_guidedpls.R` (read `.mtx`, fit, label transfer, write) as one process with the guidedPLS 1.3.1 library, 1 thread, median of 3 runs with `/usr/bin/time` (`output/v1.3.1/main/timing/sequential_job_times.csv`). About 45 s (PBMC) of the 49 s is reading the `.mtx` files; the fit takes 1.2-1.5 s. The machine was not idle (load 4-5 from another session).
- PBMC / Organogenesis baselines: the existing Snakemake `benchmark:` files (`output/{dataset}/benchmark/`), not re-run. The gPLS memory is the true peak from `/usr/bin/time`; the baselines are Snakemake's sampled `max_rss`.
- BMMC: Snakemake `benchmark:` values of the revision jobs (embedding step only, evaluation excluded), run in parallel with other jobs. gPLS from the 1.3.1 run, baselines from the 2026-12-08/09 run. Comparable only roughly.
- PBMC / Organogenesis accuracy: gPLS from the 1.3.1 container run (`output/v1.3.1/main/`), baselines from the existing predictions. These gPLS values use all components and move with the solver and the BLAS build (see `report/v1.3.1/summary.md`).
- The UMAPs, per-class F1 heatmaps, alluvial plots and confusion matrices are still the v1.2.0 versions.

## Pamona UMAP (revision, added 2026-12-22)

| File | Use | Content |
|---|---|---|
| `supplementary/PBMC/SuppFig_pbmc_pamona_umap.png` | supplementary (no number assigned yet) | UMAP of the Pamona embeddings on PBMC, same grammar as Fig. 3A: rows = modality / coarse-grained cell type (the guide) / cell type; columns = Pamona with the guide as prior (γ = 0.5, left) and Pamona without prior (right). Points only, transparent, no legend; the three `Fig3_umap_legend_*.png` legends apply (same palettes). |

- Pamona was run only in the revision analysis (2026-12-08), on a **3,000 + 3,000 nuclei subsample** of PBMC (O(n²) memory), not on the 10,000 nuclei of Fig. 3A, so it is not a fifth column of Fig. 3A. Accuracy on that subsample: 0.767 with the guide prior, 0.571 without (`report/revision/RESULTS.md`).
- Nothing was re-run for the figure: `src/rev_plot_pamona_umap.R` reads `output/revision/runs/PBMC_paired/g5/{pamona,pamona_noprior}` and uses the UMAP settings of Fig. 3A (30 neighbours, min_dist 0.3, cosine, seed 42).
- Pamona also has BMMC results (70 scenarios); no UMAP was drawn for them.

### Pamona on all 10,000 PBMC nuclei (added 2026-12-22)

Pamona was additionally run on the full PBMC data (10,000 + 10,000 nuclei; `output/pamona_full/`, the 3,000-nuclei revision results are untouched) so that it can be shown next to the four methods of Fig. 3.

| File | Use | Content |
|---|---|---|
| `main/Fig3B_pbmc_method_accuracy_v1.3.1_with_pamona.png` | main (B1 with a fifth bar) | gPLS 0.610, Seurat 0.867, Harmony 0.317, Scanorama 0.476, **Pamona 0.679** |
| `main/Fig3B_pbmc_method_time_v1.3.1_with_pamona.png` | main (B2 with a fifth bar) | gPLS 49 s, Seurat 97 s, Harmony 61 s, Scanorama 85 s, **Pamona 1,595 s** |
| `main/Fig3B_pbmc_method_memory_v1.3.1_with_pamona.png` | main (B3 with a fifth bar) | gPLS 2.8 GB, Seurat 7.7, Harmony 8.3, Scanorama 5.7, **Pamona 19.8 GB** |
| `main/Fig3_method_legend_with_pamona.png` | legend | Dark2, five methods (Pamona = fifth colour) |
| `main/Fig3A_pbmc_pamona_umap.png` | main (fifth column of A) | Pamona (guide prior) UMAP of all 20,000 cells, 3 rows as in Fig. 3A, same UMAP settings and palettes |
| `supplementary/PBMC/SuppFig_pbmc_pamona_umap_full.png` | supplementary | Same, two columns: guide prior / no prior (full data). `SuppFig_pbmc_pamona_umap.png` is the earlier 3,000-nuclei version. |

- Pamona = guide (5 broad lineages) as prior, γ = 0.5, Pamona 0.1.0 unmodified, 30 PCs per modality as input, seed 42 (internal seed 666). Without the prior: accuracy 0.600, 2,094 s, 19.1 GB.
- Accuracy on the full data (0.679, 95% CI 0.669-0.688) is lower than on the 3,000-nuclei subsample (0.767).
- Pamona time / memory: `/usr/bin/time` of `src/rev_pamona.py` (reads the PCs, runs Pamona, writes the embedding; PCA and label transfer not included), 4 threads, the two Pamona runs in parallel on an otherwise idle machine. Not the same scope as the other bars (which include input loading and label transfer), but the difference is far larger than the scope effect.
- Metrics: `report/revision/pamona_full/`.

## Notes on supplementary curation

- Per the manuscript scope, only the four supplementary figures listed above are required from this repository; the auxiliary plots produced by the workflow (per-condition gPLS UMAPs, bar plots of overall accuracy / ARI / NMI, method-comparison UMAPs for both datasets, label-flow panels for Organogenesis, etc.) are intentionally **not** copied into `plot/Figures/supplementary/`. They remain in `output/{dataset}/figures/` for reference and can be regenerated by re-running the Snakemake workflow.
- For PBMC, the per-method gPLS file naming drops the `germlayer` / variant suffix because PBMC uses a single guide condition.
- The Organogenesis Scanorama embeddings were re-run on 2026-06-01 to fix synthetic cell IDs (`RNA_0`, `RNA_1`, …) that were preventing the broad-lineage join in the method-comparison UMAP. This does not affect the per-class F1 heatmap (S6), which depends only on the predicted labels.
