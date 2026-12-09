# Revision analyses — design (BIOINF-2026-2613, single-cell benchmark)

Written 2026-12-08, before the production runs; method table amended 2026-12-09 (comparison policy change, see `RESULTS.md` §0). Results are in `RESULTS.md`.
Workflow: `workflow/revision.smk` (target `revision`), config block `revision:` in `config/config.yaml`.

## 0. Findings from the audit of the existing PBMC benchmark

| Item | Finding |
|---|---|
| Donor | `pbmc_granulocyte_sorted_10k` is **one donor** (10x: healthy female, 25 y). No donor ID in the h5 / per-barcode metrics. A donor-level hold-out is **impossible** with the existing data. |
| Cells | RNA and ATAC matrices are the **same 10,000 nuclei** (suffix `_R` / `_A`); pairing is hidden from the methods but the two cell sets are identical. |
| Evaluation label | `celltype` (11 classes) = RNA Seurat clusters (res 0.5) named by marker-module scores. The ATAC "truth" is the RNA-derived label of the same nucleus. |
| Guide | `broad_lineage` (5 classes) is a deterministic coarsening of `celltype`. So the guide given for the **query (ATAC) cells is derived from their evaluation label**. This is the premise of the method (metadata known on both sides), not a bug, but it means part of the accuracy is obtainable from the guide alone → quantified by the metadata-only baseline (Analysis B). |
| Guide-only accuracy | Predicting the most frequent RNA `celltype` inside each guide class gives **0.566** on the same cells (guided-PLS: 0.616). |
| kNN protocol | One direction only (reference RNA → query ATAC), k = 11, majority vote, Euclidean distance on per-modality z-scored scores, r = min(18, k_gPLS) = 5 components. |
| Null component | With a one-hot guide of I classes the guided matrix has rank ≤ I − 1 (row-standardised one-hot rows sum to zero). `guidedPLS()` returns k = I components; the 5th PBMC singular value is 1e-11 and its vectors are an arbitrary null-space direction (differs between runs; correlation 0.82 between two runs). Dropping it changes accuracy 0.616 → 0.644. Reported as `gpls` (as published, all I components) and `gpls_rank` (numerically non-null components only). |
| Class size | `guidedPLS()` aggregates **class sums** (not means) of row-standardised cells, then column-scales; large classes weigh proportionally more (Reviewer 2's point). Column weights on Y cannot change this because Y is row-standardised inside the package. |
| Leakage in baselines | Seurat / Harmony / Scanorama use RNA `celltype` of the reference only. No method reads the query `celltype`. HVG / TF-IDF / top-peak selection are unsupervised. |

## 1. Data

- **PBMC** (existing; one donor): `output/PBMC/preprocess/*.rds`, re-used read-only.
- **BMMC multiome, GSE194122** (NeurIPS 2021 Open Problems; newly downloaded, 2.9 GB gz / 3.1 GB h5ad in `data/BMMC/`): 69,249 paired nuclei, **10 donors, 4 sites, 13 batches** (`s{site}d{donor}`), 22 author-annotated cell types, peak counts (116,490), author-supplied gene activity. Donor 1 was profiled at sites 1, 2, 4 and donor 3 at sites 1, 3, which separates donor from site effects. Tissue differs from PBMC (bone marrow); this is stated wherever the two are compared. A second-donor 10x PBMC multiome exists (NextGEM, male 30–35) but would need a 3.5 GB fragment file, our own GAM and an independent marker-based annotation (label-correspondence noise), so BMMC was preferred.

## 2. Scenarios (a scenario = RNA cell set + ATAC cell set)

For each of the 11 BMMC batches with ≥ 4,000 nuclei (8 donors: 1, 2, 3, 4, 5, 8, 9, 10; s3d6 and s3d7, i.e. donors 6 and 7, are excluded for size; note added 2026-12-09) two **disjoint** random sets S1, S2 of 2,000 nuclei are drawn (seed 42 + CRC32(batch)).

| Class | RNA | ATAC | n |
|---|---|---|---|
| `same_cells` (what the PBMC benchmark does) | S1 of batch b | S1 of batch b | 11 |
| `same_donor_same_site` — disjoint nuclei, same library. **Not** a donor hold-out. | S1(b) | S2(b) | 11 |
| `cross_donor_same_site` | S1(a) | S2(b), same site, other donor | 20 ordered pairs (all) |
| `same_donor_cross_site` | S1(a) | S2(b), same donor, other site | 8 ordered pairs (all) |
| `cross_donor_cross_site` | S1(a) | S2(b) | 20 ordered pairs drawn with seed 42 |

The query set S2(b) is identical in the last four classes, so "same donor vs other donor" is compared on the same query cells. HVG, TF-IDF and top-peak selection are recomputed per scenario. Guide for BMMC: `g6` (T / NK_ILC / B / Myeloid / Erythroid / Progenitor), analogous to the PBMC broad lineage.

PBMC scenarios: `PBMC_paired` (= existing benchmark), `PBMC_balanced` (each guide class capped at 457 cells), `PBMC_mismatchT` (T cells down-sampled to 20 % in ATAC only).

## 3. Methods and the information each one receives

| Method | Features | Guide labels (both modalities) | Feature link | Notes |
|---|---|---|---|---|
| `gpls` | HVG, peaks | yes | no | `guidedPLS()` as in the manuscript |
| `gpls_rank` | same | yes | no | `gpls` without numerically null components |
| `meta_majority` | none | yes | no | metadata-only: most frequent reference cell type within the guide class |
| `centroid` | HVG, peaks | yes | no | metadata-only signal averaging: cells scored against the per-class aggregated profiles (the matrices that enter guided-PLS) **without** the cross-modal SVD |
| `pca` | HVG, peaks | no | no | per-modality PCA (30), unaligned; negative control |
| `pca_procrustes` | HVG, peaks | yes | no | per-modality PCA + orthogonal Procrustes on class centroids |
| `aggpca`, `aggpca_ls` (added 2026-12-09) | HVG, peaks | yes | no | Metadata-aggregated PCA, same formulation as guidedPLS-experiments-sim `fit_aggpca()`: category means → centre across categories → unit-Frobenius block scaling → SVD of [B1 B2] → projection with unit-norm loadings / least squares; d = K − 1, raw scores. `_z` variants: plus per-modality z-scoring |
| `gpls_raw` (added 2026-12-09) | HVG, peaks | yes | no | `guidedPLS()` scores, K − 1 non-null components, **no** per-modality z-scoring (the post-processing of sim and of `aggpca*`); completes the 2 × 2 of method × post-processing |
| `gcca` (**dropped from the comparison 2026-12-09**; not a workflow target any more, 2026-12-08 runs archived in `tables/archive/`) | HVG, peaks | yes | no | metadata-guided CCA on whitened per-modality PCs (guided-PLS objective under unit-variance constraints). The package's `sumcor=TRUE` path needs dense p×p covariances (3,000 + ~30,000 features) and is not feasible on raw features. |
| `pamona` | 30 PCs / modality | yes (prior M, γ = 0.5) | no | Pamona 0.1.0 unmodified; `pamona_noprior` = M = None |
| `seurat`, `harmony`, `scanorama` | HVG ∩ GAM | no | GAM | existing scripts, unchanged |
| `gpls_gam` (exploratory) | HVG, GAM | yes | GAM as X2 | guided-PLS after feature conversion |
| `gpls_classmean`, `gpls_classsqrt` | HVG, peaks | yes | no | **variants**, not the published definition: class sums ÷ n_c or ÷ √n_c |

## 4. Evaluation

- kNN label transfer, k = 11, majority vote (ties → alphabetical), **both directions** (`rna2atac` = manuscript; `atac2rna`), and their mean. Seurat's `rna2atac` uses its own `TransferData`; its CCA embedding is scored separately.
- Accuracy, balanced accuracy, macro-F1, ARI, NMI; accuracy on query cells whose type exists in the reference; guide-level accuracy.
- FOSCTTM (label-free; 0 = perfect, 0.5 = random) for scenarios with identical paired cells.
- Uncertainty: bootstrap 95 % CI over query cells (B = 1000) within a scenario; mean ± SD and paired differences across batches / donor pairs between scenario classes.
- Wall time and max RSS from Snakemake `benchmark:`.

## 5. Granularity / imbalance (Analysis D)

PBMC guides with 2 / 3 / 5 / 7 / 11 (= evaluation label, oracle) / 17 (RNA clusters) classes; BMMC guides with 3 / 6 / 10 / 22 classes. Per condition: class-size distribution, singular values, numerical rank (d_i/d_1 > 1e-8), effective rank exp(H(d/Σd)), split-half reproducibility of loadings (|cos| ≥ 0.5 and non-null ⇒ "informative", a working definition), and accuracy / FOSCTTM as a function of the number of components. Imbalance: natural vs balanced vs modality-mismatched composition, and the two class-size-normalised variants.

## 6. Seeds

`revision.seed = 42` drives: BMMC cell sets (42 + CRC32(batch)), choice of cross-site pairs, PBMC balanced / mismatch subsets, Pamona subsampling, split-half splits, bootstrap, irlba start vectors (`set.seed`), Seurat / Harmony / Scanorama (existing scripts' seed argument). Pamona re-seeds itself with its hard-coded 666.

## 7. Known limitations fixed before running

- BMMC is bone marrow, not PBMC; absolute numbers are not comparable with the PBMC panel, only the within-BMMC contrasts are.
- BMMC cell-type labels come from the dataset authors (per-batch annotation using both modalities); the guide is again a coarsening of the evaluation label.
- BMMC baselines use the authors' gene activity (log-normalised, back-transformed with expm1), not a Signac GAM recomputed from fragments.
- Pamona is run on ≤ 3,000 cells per modality (O(n³)); on PBMC all methods are additionally re-scored on that same subset.
- JIVE / LMF / MOCSS and other repositories are out of scope.
