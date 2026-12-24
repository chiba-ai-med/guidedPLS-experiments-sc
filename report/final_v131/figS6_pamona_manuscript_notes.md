# Fig. S6 with Pamona: replacement text for the manuscript (2026-12-24)

原稿担当者向けメモ。論文本体と回答書は編集していない。原稿ファイルはこのリポジトリにないので、下の「現行」はリポジトリ内の文案(`docs/final_revision_v131.md` §8、`report/revision/RESPONSE_DRAFT.md`)に基づく。実際の原稿の該当文は著者が確認のうえ差し替えること。

数値の出典: `report/final_v131/tables/figS6_organogenesis_methods.csv`、`cost_measurement_scope.csv`。この結果は Zenodo の `paper-r1`(commit `0bdcf01`)には含まれない。Supplementary Table S6 の SHA を更新する場合は、commit 後に新しいタグと Release が必要。

## 事実(書き換えの前提)

- Germ-layer accuracy, all 9,977 ATAC cells: gPLS 0.417 (4,158), Seurat 0.862 (8,601), Harmony 0.729 (7,275), Scanorama 0.704 (7,021), Pamona 0.441 (4,398). Stage-wise majority label: 0.650 (6,487).
- gPLS は 5 手法中で最も低い(変わらず)。Pamona は下から 2 番目で、gPLS との差は 0.024(240 細胞)。検定・信頼区間なし。
- メタデータ(stage)を使う 2 手法(gPLS、Pamona)はどちらも 0.650 を下回る。メタデータを使わない 3 手法は 0.70 以上。
- Pamona: 埋め込み工程のみで 1,146 s、19.7 GB(1 回、4 スレッド)。測定範囲が他と違う。
- S6a の gPLS 列は UMAP ではなく、標準化した 2 成分の散布図。

## 確認が必要な表現

- 「the other three methods」「the three other methods」→ 比較手法が 4 つになったので、**"Seurat, Harmony and Scanorama"** と名前で書くか **"the other four methods"** に直す。
- 「guided-PLS was the least accurate method」→ 5 手法でも成り立つ。"of the five methods" と数を合わせる。
- 「all compared methods outperformed guided-PLS by a wide margin」のような表現があれば不可。Pamona との差は 0.024。
- 「UMAP of the embeddings of gPLS …」→ gPLS 列は UMAP ではない。
- Pamona を "run on PBMC only" と書いている箇所(Methods)→ 器官形成データでも実行した。
- 時間・メモリについて「fastest / slowest / N-fold」は書かない(測定範囲が違う)。

## Methods §2.4 (Pamona)

現行(文案):
> **Pamona.** Pamona (v0.1.0) was run on 30 principal components per modality for all 10,000 + 10,000 PBMC nuclei, with the metadata supplied as a prior (γ = 0.5 for cell pairs sharing a category).

差し替え案:
> **Pamona.** Pamona (v0.1.0) was run on 30 principal components per modality, computed separately for RNA and ATAC and standardised, with the metadata supplied as a prior (γ = 0.5 for RNA–ATAC cell pairs sharing a category and 1 otherwise). All cells were used without subsampling: 10,000 + 10,000 nuclei for the PBMC data (prior: coarse-grained cell type) and 10,000 RNA + 9,977 ATAC cells for the organogenesis data (prior: developmental stage). No cell pairing was provided.

Computational cost の段落で Pamona に触れている文:
> … and for Pamona they cover the embedding step only (principal component analysis and label transfer not included; one run for each data set). The measured intervals differ, and the values are not a ranking of speed.

(現行の "executed at the same time as another Pamona run" は PBMC の実行だけに当てはまる。器官形成の実行は単独。両方を書くなら: "one run per data set; the PBMC run was executed at the same time as another Pamona run".)

Label transfer の段落は Pamona を既に含むので変更不要。器官形成データについて補うなら:
> For the organogenesis data the transferred cell-type label was then converted to a germ layer (see below); the vote was taken on cell types, not on germ layers.

## Results §3.4 (organogenesis)

現行(文案):
> On the organogenesis data, with developmental stage as the metadata (three categories, two components), germ-layer accuracy was 0.417 for guided-PLS, 0.862 for Seurat, 0.729 for Harmony and 0.704 for Scanorama (Fig. S6); guided-PLS was the least accurate method on this data set. The most frequent germ layer among RNA cells was mesoderm at each of the three developmental stages. Assigning the corresponding stage-wise majority label to ATAC cells yielded an accuracy of 0.650, compared with 0.417 for guided-PLS.

差し替え案:
> On the organogenesis data, with developmental stage as the metadata (three categories, two components), germ-layer accuracy was 0.417 for guided-PLS, 0.862 for Seurat, 0.729 for Harmony, 0.704 for Scanorama and 0.441 for Pamona given the stage as a prior (Fig. S6); guided-PLS was the least accurate of the five methods on this data set. The most frequent germ layer among RNA cells was mesoderm at each of the three developmental stages. Assigning the corresponding stage-wise majority label to ATAC cells yielded an accuracy of 0.650, which neither of the two methods that use the stage (guided-PLS, 0.417; Pamona, 0.441) reached.

時間・メモリに触れる場合:
> The embedding step of Pamona alone took 1,146 s and 19.7 GB, and the guided-PLS job, from reading the prepared matrices to the written output, took 34 s and 2.2 GB (different measured intervals; Fig. S6b).

## Fig. S6 caption

差し替え案:
> **Fig. S6. Integration of single-cell RNA and ATAC profiles of mouse organogenesis.** (a) Embeddings of gPLS (metadata: developmental stage; two components), Seurat, Harmony, Scanorama and Pamona (stage as prior) for 10,000 RNA and 9,977 ATAC cells, coloured by modality (top), stage (middle) and germ layer (bottom). For gPLS the two components are plotted directly after standardisation within each modality; for the other methods a UMAP of the embedding is shown. (b) Germ-layer accuracy, wall time and peak memory. Each transferred cell-type label was converted to a germ layer with the cell-type grouping of the RNA atlas and compared with the germ-layer annotation distributed with the ATAC data; all 9,977 ATAC cells were scored, and the two cell types without an assigned germ layer (neuromesodermal progenitors, primordial germ cells) were counted as errors when predicted. Time and memory: gPLS, from reading the prepared matrices to the written output, median of three runs; ‡ from reading the preprocessed objects to the written output, a single earlier run; † embedding step only (principal component analysis and label transfer not included), a single run. The measured intervals differ and are not a ranking of speed.

## Fig. S6 alt text

> Two-panel figure. Panel a: a grid of scatter plots with five columns (gPLS, Seurat, Harmony, Scanorama, Pamona) and three rows coloured by modality, developmental stage and germ layer. The gPLS column shows its two standardised scores as one overlapping cloud in which RNA and ATAC cells share the same region and the three stages occupy different parts; germ layers overlap. Seurat shows RNA and ATAC cells mixed, with germ layers in separate clusters. Harmony, Scanorama and Pamona show RNA and ATAC cells largely in separate regions; in the Pamona column cells are arranged by stage. Panel b: three bar charts for the five methods. Germ-layer accuracy: gPLS 0.417, Seurat 0.862, Harmony 0.729, Scanorama 0.704, Pamona 0.441. Wall time: 34, 89, 59, 87 and 1,146 seconds. Peak memory: 2.2, 8.3, 7.4, 6.5 and 19.7 gigabytes. The time and memory values cover different parts of each analysis.

(「RNA と ATAC が同じ領域に重なる」は標準化の結果を含む見た目の記述。統合の良さの根拠にはしない。)

## Supplementary Note S3

Pamona の設定を書いている箇所に、器官形成データの実行を足す:
> For the organogenesis data, Pamona received the same two matrices as guided-PLS (3,000 highly variable genes for RNA; 63,624 TF-IDF-normalised peaks for ATAC), each reduced to 30 standardised principal components, and the developmental stage of each cell as the prior (γ = 0.5 for RNA–ATAC pairs of the same stage, 1 otherwise; n_neighbors = 10, ε = 0.001, λ = 1.0, output dimension 30). All 10,000 RNA and 9,977 ATAC cells were used. Cell types and germ layers were not used at any step before scoring. Labels were transferred from RNA to ATAC by a majority vote among the 11 nearest RNA cells (Euclidean distance) in the 30-dimensional Pamona embedding.

gPLS 列の表示について一文:
> Because guided-PLS yields two components with three stages, panel a of Fig. S6 shows these two scores directly (standardised within each modality, as used for label transfer) rather than a UMAP.

## Response to Reviewers 2.4

(比較手法の追加を求めるコメントへの回答に足す文)
> We also ran Pamona on the organogenesis data, with all 10,000 RNA and 9,977 ATAC cells and the developmental stage as its prior. Its germ-layer accuracy was 0.441, compared with 0.417 for guided-PLS, 0.862 for Seurat, 0.729 for Harmony and 0.704 for Scanorama (Fig. S6). Both methods that rely on the stage remained below the accuracy obtained by assigning the stage-wise majority germ layer (0.650); we state this as a limitation of stage-level metadata for this task.

## Response to Reviewers 3.3

(Fig. S6 の UMAP の見え方、または計算コストに関するコメントへの回答に足す文)
> In the revised Fig. S6a, the guided-PLS column no longer shows a UMAP. With three stages guided-PLS has two valid components, and a UMAP of two-dimensional data added a layout artefact without adding information; we now plot the two standardised scores directly and label the axes of each column in the figure.

> Fig. S6b now includes Pamona. Its embedding step took 1,146 s and 19.7 GB for these 19,977 cells. As for Fig. 4b, the measured intervals differ between methods (stated in the caption), and we do not present the values as a ranking of speed.

`RESPONSE_DRAFT.md` §1.8 の「Seurat was more accurate than guided-PLS … on the organogenesis data (0.862 vs 0.417; Fig. S6)」は数値が変わらないのでそのまま使える。§1.9 に Fig. S6 の手法を列挙している文があれば Pamona 0.441 を足す。
