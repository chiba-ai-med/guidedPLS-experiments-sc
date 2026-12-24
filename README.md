# guidedPLS-experiments-sc

[![DOI](https://zenodo.org/badge/github/1198431033.svg)](https://doi.org/10.5281/zenodo.25587057)

A reproducible Snakemake workflow that benchmarks **guided-PLS** for the integration of single-cell multi-omics data (scRNA-Seq / scATAC-Seq) against established baseline methods (Seurat, Harmony, Scanorama). Primary dataset: 10x Genomics 10k PBMC scMultiome (paired RNA + ATAC, ~12k cells, ~10 cell types). Mouse organogenesis (E8.5–E10.5, 41 cell types) is included as a larger-scale stress test in the supplementary.

This repository is one of four sibling repositories that together support a single manuscript on guided-PLS:

- [`chiba-ai-med/guidedPLS-experiments-sc`](https://github.com/chiba-ai-med/guidedPLS-experiments-sc) — **this repository** (single-cell multi-omics, Figure 3)
- [`chiba-ai-med/guidedPLS-experiments-sim`](https://github.com/chiba-ai-med/guidedPLS-experiments-sim) — synthetic-data benchmark (Figure 2)
- [`chiba-ai-med/guidedPLS-experiments-bulk`](https://github.com/chiba-ai-med/guidedPLS-experiments-bulk) — bulk multi-omics experiments
- [`chiba-ai-med/ImageRegistration-experiments3`](https://github.com/chiba-ai-med/ImageRegistration-experiments3) — image-registration experiments

## Workflow

The pipeline is driven by a single top-level `workflow/Snakefile` that `include:`s the six sub-workflows listed below. Each sub-workflow is shared across datasets where possible; dataset-specific preprocessing is split into its own `.smk` file.

- **workflow/preprocess_pbmc.smk**: Preprocessing of the 10x 10k PBMC scMultiome dataset (paired RNA + ATAC from the same cells, ~12k cells). Seurat clustering on RNA + marker-gene scoring assigns `celltype` (~10 categories) and `broad_lineage` (T/B/NK/Myeloid/Other). Signac is used for TF-IDF on peaks and to build the Gene Activity Matrix for the baselines.
- **workflow/preprocess_organogenesis.smk**: Preprocessing of Organogenesis scRNA-Seq (GSE186068/GSE186069) and scATAC-Seq (CNP0003941) data for E8.5, E9.5, and E10.5 embryos.
- **workflow/prepare_inputs.smk**: Construction of guided-PLS input matrices `X1`, `X2`, `Y1`, `Y2` from the preprocessed objects, parameterized by guide condition.
- **workflow/run_guidedpls.smk**: Execution of guided-PLS across all guide conditions defined in `config/config.yaml`.
- **workflow/run_comparison.smk**: Execution of baseline integration methods (`Seurat`, `Harmony`, `Scanorama`).
- **workflow/evaluate.smk**: Quantitative evaluation (accuracy, balanced accuracy, ARI, NMI, macro/weighted F1, per-class F1) and visualization (bar plots, confusion matrices, per-class F1 heatmap, gPLS latent-space UMAP, method-comparison UMAP, true→predicted alluvial flow).

![](https://github.com/chiba-ai-med/guidedPLS-experiments-sc/blob/main/plot/Snakefile.png?raw=true)

A static HTML report covering all rules is available at `report/Snakefile.html` (regenerable via `bash workflow/report.sh`).

## Requirements

- Bash: GNU bash 4.0+
- Snakemake: 8.10.0
- Graphviz: any recent version (used by `workflow/dag.sh` to render the DAG)
- R (≥ 4.3) with `guidedPLS`, `Seurat`, `Harmony`, `Signac`, `ArchR`
- Python (≥ 3.10) with `scanorama`, `scanpy`, `scikit-learn`

The recommended environment on the development machine is the `snakemake` conda env, which already bundles Snakemake and Graphviz:

```bash
conda activate snakemake
```

R- and Python-side dependencies are isolated in separate conda envs (`r-guidedpls`, `r_4.3`, etc.) and are invoked from individual rules.

## How to reproduce this workflow

### In Local Machine

```bash
# Full pipeline (all datasets, all guide conditions, all methods)
snakemake -s workflow/Snakefile --cores 8 -p

# Single dataset
snakemake -s workflow/Snakefile --cores 8 -p dataset --config dataset=Organogenesis
snakemake -s workflow/Snakefile --cores 8 -p dataset --config dataset=Testis
```

### In Open Grid Engine

```bash
snakemake -s workflow/Snakefile -j 32 --cluster qsub --latency-wait 600
```

### In Slurm

```bash
snakemake -s workflow/Snakefile -j 32 --cluster sbatch --latency-wait 600
```

### Regenerate the DAG and the HTML report

```bash
bash workflow/dag.sh      # -> plot/Snakefile.png
bash workflow/report.sh   # -> report/Snakefile.html
```

## Revision analyses (BIOINF-2026-2613)

Additional analyses for the reviewer response live in `workflow/revision.smk` (included by the main Snakefile,
not part of the default `all` target) and write only to `output/revision/` and `report/revision/`;
the main results and figures are not touched.

```bash
# one-off: extra Python packages (Pamona, POT, anndata) on top of the r-guidedpls env
/home/koki/anaconda3/envs/r-guidedpls/bin/python3 -m venv --system-site-packages envs/revision-venv
envs/revision-venv/bin/pip install -r envs/revision-requirements.txt
# one-off: BMMC multiome (GSE194122, 2.9 GB) -> data/BMMC/, then `gunzip -k` (3.1 GB)
#   GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad

export PATH=/home/koki/anaconda3/envs/r-guidedpls/bin:$PATH
conda activate snakemake
snakemake -s workflow/Snakefile --cores 16 --resources scanorama=1 pamona=3 -p revision
```

`--resources scanorama=1` is required (the existing Scanorama script uses fixed temp-file names).
Needs the PBMC pipeline outputs (`output/PBMC/`), ~17 GB under `output/revision/`, about 1.5 h on 26 cores.
Design: `report/revision/DESIGN.md`; results, tables and figures: `report/revision/RESULTS.md`,
`report/revision/tables/`, `report/revision/figures/`. Parameters and the seed: `revision:` block in `config/config.yaml`.

## Re-computation with guidedPLS 1.3.1

The conditions that depended on `guidedPLS()` 1.2.0 or on the local Metadata-aggregated PCA code were recomputed
with the released package 1.3.1 (`guidedPLS(solver = "qr")`, `aggrPCA()`), taken from the container
`ghcr.io/rikenbit/guidedpls:e6c1678` (the commit of release v1.3.1). Workflow: `workflow/v131.smk`
(targets `v131_runs`, `v131`; not part of `all` or `revision`). It writes only to `output/v1.3.1/` and
`report/v1.3.1/`; the old results stay as they are. Everything else (Seurat, Harmony, Scanorama, Pamona, ...)
is carried over unchanged.

```bash
export PATH=/home/koki/anaconda3/envs/r-guidedpls/bin:$PATH
conda activate snakemake            # needs singularity >= 3.6
snakemake -s workflow/Snakefile --cores 16 --use-singularity -p v131_runs    # 323 fits + 4 main-analysis fits, evaluation
snakemake -s workflow/Snakefile --cores 4  --use-singularity -p v131         # merged tables, old-vs-new comparison
# if singularity unpacks the image for every job (no setuid / squashfuse), unpack it once and add
#   --config v131_container=/abs/path/to/sandbox
bash workflow/v131_bench.sh 3 4     # solver timing (idle machine; conda env + container)
```

Summary (Japanese): `report/v1.3.1/summary.md`. Requires the old outputs under `output/revision/`, `output/PBMC/`,
`output/Organogenesis/` (inputs and the old results to compare against).

## Outputs

Raw data (`data/`, ~36 GB) and intermediate Snakemake outputs (`output/`, ~14 GB) are excluded from version control via `.gitignore` and must be regenerated by running the workflow.

The persistent, version-controlled outputs are:

- `output/{dataset}/evaluation/metrics.csv` — summary metrics (accuracy / ARI / NMI / F1) per method
- `output/{dataset}/evaluation/per_class_f1.csv` — per-class F1 scores
- `output/{dataset}/figures/` — automatically generated figures for every method:
  - bar plots (accuracy, balanced accuracy, ARI, NMI)
  - confusion matrices (one per method)
  - **per-class F1 heatmap** (method × cell type)
  - **gPLS latent-space UMAPs** (one combined panel per guide condition, plus per-axis panels)
  - **method-comparison UMAP** (all methods side-by-side)
  - **label-flow alluvial** plots (true → predicted cell type, one per method)
- `plot/Figures/` — manuscript-quality figures, hand-curated from `output/{dataset}/figures/` and any additional plots produced ad hoc. `plot/Figures/main/` is the canonical source for figures included in Fig. 3 of the paper; `plot/Figures/supplementary/` holds the supporting panels. See `plot/Figures/figure_index.md` for the mapping.

## License

Copyright (c) 2026 Artificial Intelligence Medicine. Released under the [MIT License](LICENSE).

## Authors

- Koki Tsuyuzaki
