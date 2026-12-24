# Fig. S6a: Euclidean UMAP trial (2026-12-24, not adopted; comparison only)

Only the UMAP distance is changed (cosine -> Euclidean), for all four methods. The current figure and its cosine coordinates are unchanged.

- Commands (env `r-guidedpls`, HEAD `efca9f0`):
  `Rscript tests/test_figS6_euclidean.R`; `Rscript src/figS6_euclidean.R check umap verify_cosine`; `Rscript src/figS6_euclidean.R plot`
- R 4.5.1, uwot 0.2.4. Per method: `set.seed(42); uwot::umap(emb, n_neighbors = 30, min_dist = 0.3, metric = "euclidean", n_threads = 4)`; other arguments at their defaults. Actual calls: `umap_calls.log`.
- Input: the numeric columns of the four embedding files as they are (gPLS 2 valid components, raw scores; Seurat 30; Harmony 30; Scanorama 100), RNA 10,000 + ATAC 9,977 = 19,977 cells each. No scaling, normalisation, PCA or subsampling. Checks: `inputs_check.csv` (the four files have the same cell set and row order; metadata and the cosine control are still matched by cell ID).
- Cache: the Euclidean step never reads `figS6_umap_coords.csv`; all four methods were computed anew and saved to `output/final_v131/Organogenesis/figS6_umap_coords_euclidean.csv`. `euclidean_coords_check.csv`: 19,977 x 2, all finite, no cell with the cosine coordinates.
- Control: the kept cosine coordinates of the current (2 valid components) figure. Recomputing cosine with the same inputs and settings reproduces them (max. absolute difference 5e-14, `cosine_control_recomputed_check.csv`); the recomputed copy is in `output/final_v131/Organogenesis/euclidean_trial/` and is not used in any figure.
- Unchanged (sha256 before/after, 146 files): embeddings, cosine coordinates, predictions, all existing figures under `plot/Figures/`, all tables under `report/final_v131/`. kNN, scoring, time and memory were not rerun.
- Figures (PDF + 300 dpi PNG): `plot/Figures/supplementary/Organogenesis/euclidean_trial/` — `FigS6a_euclidean`, `FigS6_composite_euclidean`, `FigS6_compare_{modality,stage,germ_layer}`.

What the figures show (description of the layouts only; no claim about integration accuracy):
- gPLS: the thread-like layout is specific to cosine. With Euclidean distance the cells form one continuous sheet. RNA and ATAC occupy different sides of the sheet with an overlap zone; stages form broad regions with mixing; germ layers are largely intermixed.
- Seurat, Harmony, Scanorama: the overall picture is the same with both distances (Seurat: modalities mixed, germ layers separated; Harmony and Scanorama: RNA and ATAC largely in separate regions), with differences in the arrangement of the islands.

## gPLS without UMAP (added the same day)

`Rscript src/figS6_euclidean.R scores` -> `FigS6_gpls_scores_direct` (PDF + PNG): the two valid gPLS components plotted directly, as raw scores and as scores standardised within each modality (the kNN input). No UMAP. Drawing order as in the other panels (RNA first, ATAC on top). Raw scores: the SD of ATAC is about 4-5 times that of RNA (RNA 1.9 / 2.4, ATAC 9.2 / 8.9), so the RNA cells lie in a small region inside the ATAC cloud.

## 判断待ちのメモ (2026-12-24、著者コメントを受けて)

- 著者コメント: 有効成分が 2 つなら UMAP は不要で、2 成分をそのまま描けばよい。→ 妥当。UMAP を通さなければ、糸状 (cosine) や面状 (Euclidean) といった UMAP 由来の形が入らない。
- S6a の gPLS 列の候補は 4 つ。どれも未採用で、現行図は cosine UMAP のまま。
  1. cosine UMAP (現行)。2 次元では角度だけで近傍が決まり、糸状になる。
  2. Euclidean UMAP (`FigS6a_euclidean`)。糸状は消えて 1 枚の面になる。
  3. 生スコアの散布図 (`FigS6_gpls_scores_direct` 上段)。加工なし。ただし ATAC の SD が RNA の 4〜5 倍あり、RNA は ATAC の雲の内側に隠れて見えにくい。
  4. モダリティ別に標準化したスコアの散布図 (同 下段、3 行×4 列版は既存の `FigS6_organogenesis_method_umap_gpls_as_scores`)。kNN の入力そのもので、精度 0.417 と対応する。RNA と ATAC の重なりは標準化で平均と分散を揃えた結果を含む。
- 散布図で見えること: Stage (guide) は 3 時点がはっきり別の領域に分かれ、UMAP より読み取りやすい。Germ layer は Mesoderm と Neuroectoderm が大きく重なり、分離は弱い。
- 3 か 4 を採用する場合、gPLS 列だけ軸の意味が他の 3 手法 (30〜100 次元の UMAP) と違うので、キャプションにその旨を書く必要がある。
- いずれも見た目の記述であり、統合精度の改善は主張しない。精度は 0.417 のまま 4 手法中最下位。

## 決着 (2026-12-24)

候補 4(モダリティ別に標準化したスコアの直接表示)を S6a の gPLS 列として採用し、Pamona を第 5 列に加えた。詳細は `docs/final_revision_v131.md` §13。この試作の図とコードは変更していない(`plot` モードは 4 手法の表を前提とするので、commit `0bdcf01` の表に対応する)。
