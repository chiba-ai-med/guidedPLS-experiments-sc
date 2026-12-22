# Response to Reviewers — draft for the single-cell benchmark (BIOINF-2026-2613)

Draft of 2026-12-09; Part 1 revised 2026-12-22 (sections 1.1, 1.4–1.8 rewritten on valid components, 1.9 added;
1.2 and 1.3 unchanged). What changed and why is listed at the top of Part 2. Keys of every PBMC number
(scenario, guide, method, direction, cells, dimensions, source file): `report/final_v131/tables/pbmc_values_for_response.csv`.
Part 1 is English text for the response letter (single-cell items and the comparator
policy only). Part 2 is internal (Japanese): evidence for each sentence and cautions.
Numbers: `report/revision/tables/`; details: `RESULTS.md`. Simulation numbers are quoted from
`guidedPLS-experiments-sim/docs/revision_simulation_summary.md` and must be re-checked against that repository
before submission. Reviewer / comment numbers in brackets are to be confirmed against the decision letter.

---

## Part 1. Draft responses (English)

### 1.1 Metadata-only baselines and Metadata-aggregated PCA [Reviewer 2: metadata-only baseline]

> We thank the reviewer for this suggestion. We added three analyses that receive the same inputs as guided-PLS
> (the same preprocessed feature matrices and the same metadata labels for both modalities) and no feature
> correspondence:
> (i) a *guide-only* predictor that assigns to each query cell the most frequent reference cell type within its
> metadata category; it uses no molecular features;
> (ii) *Metadata-aggregated PCA*, in which the per-category mean profiles of each modality are centred across
> categories, scaled to unit Frobenius norm per modality, concatenated and decomposed by SVD, and the cells of
> each modality are projected with the corresponding block of the loadings, rescaled to unit norm; and
> (iii) *Metadata-aggregated PCA (LS)*, which differs only in using a least-squares projection onto that block.
> Guided-PLS scores were standardised per modality and component before the nearest-neighbour search;
> Metadata-aggregated PCA scores were used as returned.
> For K metadata categories the centred aggregated matrix has rank at most K − 1. We did not fix the number of
> components at K − 1; in each fit we kept the components whose singular value d_i satisfied d_i / d_1 > 10⁻⁸
> (four components on the PBMC data with the five-category metadata, for guided-PLS and for both aggregated
> PCA variants).
>
> On the PBMC multiome data (broad-lineage metadata, 5 categories; 11 cell types evaluated; 10,000 nuclei per
> modality), label-transfer accuracy from RNA to ATAC (k = 11) was 0.566 for the guide-only predictor, 0.644 for
> guided-PLS, 0.611 for Metadata-aggregated PCA and 0.633 for Metadata-aggregated PCA (LS). In the reverse
> direction (ATAC → RNA) the values were 0.566 (guide only), 0.591 (guided-PLS), 0.656 and 0.639 (aggregated PCA
> and its LS variant). (The value 0.616 in the original submission included the fifth returned component, whose
> singular value is numerically zero; see our response on the rank of the guided matrix.)
> On the bone-marrow multiome data used for the cross-donor analysis (below), the mean accuracy of
> Metadata-aggregated PCA (LS) was higher than that of guided-PLS in each of the five groups of scenarios: by
> 0.02 in the two groups in which both modalities came from the same library (higher in 7 of 11 and 8 of 11
> scenarios) and by 0.10–0.12 in the three groups in which they came from different libraries (higher in 7 of 8,
> 17 of 20 and 18 of 20 scenarios). The scenarios share donors and sites, so we report these counts and no test.
>
> We therefore do not claim that guided-PLS is more accurate than simpler metadata-driven analyses. The
> revised manuscript reports these analyses next to guided-PLS: for the bone-marrow data in Fig. S7, and for the
> PBMC data in the Results text (the bars of Fig. 4 show guided-PLS, Seurat, Harmony, Scanorama and Pamona only).
> It states that a large part of the accuracy is attributable to the metadata itself, and presents guided-PLS and Metadata-aggregated PCA
> as two members of a family of metadata-guided linear integration methods that require no feature
> correspondence.

### 1.2 Metadata-guided CCA [Reviewer 2: suggested as a possible comparator]

> We examined a metadata-guided CCA. We note that, for diagonal integration, such a method is not an application
> of standard CCA (which requires matched samples) but a derived formulation that we had to define ourselves:
> the cross-covariance is replaced by the metadata-guided cross-association matrix and the within-modality
> covariances enter as constraints. In our simulations this formulation showed three problems. First, it is
> numerically fragile in high dimension: when the number of features is comparable to or larger than the number
> of samples the within-modality covariance matrices are nearly singular, and the generalized eigenproblem
> returns eigenvalues in ± pairs, so that a naive selection of the leading components gave chance-level
> cross-modal label transfer. Second, after correcting the component selection, the result depended strongly on
> the ridge parameter: with correct metadata, label-transfer accuracy was 0.73 with λ = 10⁻⁶ and reached the
> level of guided-PLS (0.99) only with λ = 100, and with a small λ the method was highly sensitive to mislabelled
> metadata. Third, it was the most expensive method (526 s and 4.2 GB for 7,200 features, against 1.7 s for
> guided-PLS with a truncated SVD and 0.2 s for Metadata-aggregated PCA). Because there is no principled,
> label-free way to choose λ and the method does not scale to the feature dimensions of the real data sets, we
> did not adopt it as a comparator in the main text. The simulation code and results are available in the
> repository.

### 1.3 Multi-block PLS [comment suggesting multi-block PLS as a comparator]

> Standard multi-block PLS relates blocks of variables measured on the same samples; it requires a one-to-one
> correspondence between the rows of the blocks and therefore cannot be applied directly to diagonal integration,
> where no sample is measured in both modalities. The only way to apply it is to first aggregate each modality
> by metadata category, so that the K categories play the role of matched samples. In that case two-block PLS
> computes the singular value decomposition of A₁ᵀA₂, where A_m is the K × p_m matrix of per-category aggregated
> profiles of modality m; this is the computation performed by guided-PLS (which uses per-category sums of
> standardised profiles; with per-category means it is the class-size-normalised variant analysed in our response
> on class imbalance). A separate multi-block PLS comparison would therefore be equivalent, or very close, to
> guided-PLS itself, and we did not add it. We now state this relationship in the Methods.

### 1.4 Same-donor PBMC benchmark / cross-donor evaluation [Reviewer 2]

> The reviewer is correct. The 10x PBMC multiome data set comes from a single donor, and the RNA and ATAC
> profiles are from the same nuclei (the pairing is hidden from all methods). We now state this explicitly and
> no longer describe it as an evaluation on independent samples. Because a donor-level evaluation is impossible
> with these data, we added the NeurIPS 2021 bone-marrow multiome data set (GSE194122; 10 donors, 4 sites,
> 13 batches, of which we used the 11 batches with at least 4,000 nuclei, covering 8 donors and all 4 sites)
> and constructed 70 scenarios in which RNA and ATAC are taken from (a) the same nuclei (11 scenarios),
> (b) disjoint nuclei of the same library (11), (c) the same donor processed at another site (8), (d) another
> donor at the same site (20), and (e) another donor at another site (20) (2,000 nuclei per modality; metadata
> with 6 lineage categories; 22 annotated cell types). Eight methods were run on all 70 scenarios (Fig. S7).
>
> For guided-PLS the mean accuracy was close in the two same-library groups (0.649 with the same nuclei and
> 0.650 with disjoint nuclei of the same library). We do not conclude from this that measuring both modalities
> in the same nuclei is irrelevant for the PBMC result: the comparison is between groups of bone-marrow
> scenarios, not a manipulation of the PBMC data. Across libraries, mean accuracy decreased for all methods, and
> more for guided-PLS (0.478 for the same donor at another site, 0.479 for another donor at the same site and
> 0.397 for another donor at another site) than for Seurat (0.763 and 0.756 within a library; 0.673, 0.613 and
> 0.552 across libraries). In the three across-library groups guided-PLS was below the guide-only predictor
> (0.559, 0.561 and 0.491), whereas Metadata-aggregated PCA (LS) remained at or slightly above it (0.581, 0.579
> and 0.517). The decrease was of similar size for another site of the same donor and for another donor at the
> same site; the design does not separate donor identity from library, site and cell-composition differences.
> The scenarios share donors and sites and are not independent replicates, so we report the per-scenario values
> and the group means and make no statistical inference across scenarios. We show all five groups in Fig. S7
> and discuss the decrease as a limitation.

### 1.5 Pamona [Reviewer 2]

> We ran Pamona (v0.1.0, unmodified) on the same preprocessed data (30 principal components per modality),
> supplying the same metadata as its prior (disagreement matrix; γ = 0.5 for cell pairs sharing a category), and
> also without a prior. On all 10,000 + 10,000 PBMC nuclei Pamona with the metadata prior reached 0.679
> [0.669, 0.688], higher than guided-PLS (0.644) and lower than Seurat (0.867); without the prior it was 0.600.
> (On an earlier random subset of 3,000 nuclei per modality the values were 0.767 for Pamona with the prior,
> 0.629 for guided-PLS and 0.835 for Seurat; Fig. 4 shows the results for all nuclei.)
> Pamona needs dense n × n matrices. Its embedding step, which does not include the PCA or the label transfer,
> took 1,595 s and 19.8 GB in a single run that was executed at the same time as the run without a prior. For
> guided-PLS, the job from reading the prepared matrices to writing the output took 47 s and 2.8 GB (one
> thread, median of three runs). The measured intervals differ, so we report the values with their scope
> (Fig. 4 and its legend) and give no ratio or ranking of speed.
> On the bone-marrow scenarios (2,000 nuclei per modality, no subsampling) the mean accuracy of Pamona with the
> prior was 0.61 and 0.60 in the two same-library groups (guided-PLS 0.65 and 0.65) and 0.41, 0.41 and 0.32
> across libraries (guided-PLS 0.48, 0.48 and 0.40).

### 1.6 Metadata granularity, rank and class imbalance [Reviewer 1; Reviewer 2: class-size normalisation]

> For a one-hot metadata matrix with K categories the centred aggregated matrices, and hence the guided
> cross-association matrix, have rank at most K − 1. The software returns K components; in our data the last one
> had a numerically zero singular value and an arbitrary direction that depended on the solver. We now keep, in
> each fit, the components with d_i / d_1 > 10⁻⁸. We varied the granularity of the metadata on PBMC (2, 3, 5, 7,
> 11 and 17 categories) and on bone marrow (3, 6, 10 and 22). On PBMC the numerical rank was K − 1 in every case
> (1, 2, 4, 6, 10 and 16), but the singular values decay quickly (with 5 categories the third and fourth are
> 5.5% and 1.2% of the first), so that the effective rank of the spectrum (the exponential of the entropy of the
> normalised singular values, a different quantity from the numerical rank) increases only from 1.0 to 3.2.
> Accuracy (RNA → ATAC) was 0.360, 0.475, 0.644 and 0.832 with 2, 3, 5 and 7 categories, against 0.434, 0.518,
> 0.566 and 0.723 for the guide-only predictor: guided-PLS was below the guide-only predictor with 2 and 3
> categories and above it with 5 and 7. With 11 and 17 categories the metadata are the evaluated cell types
> themselves or subdivisions of them, so the guide-only predictor is 1.0 by construction and these two
> conditions (guided-PLS 0.924 and 0.955) are not informative about the benefit of the molecular features.
> FOSCTTM, a label-free measure of cell-level alignment, was 0.237, 0.206, 0.172, 0.075, 0.054 and 0.068; it
> decreased up to 11 categories but was not monotone.
>
> Regarding class size: the implementation aggregates per-category sums, so each category is weighted by the
> product of its sizes in the two modalities. On PBMC (category sizes 23 to 5,137) the two largest categories
> dominate the leading components. We compared the standard aggregation with two variants, division of the
> category sums by the category size (means) and by its square root, in a re-implementation outside the
> software; the same rule for the number of components gave four components for all three. Accuracy
> (RNA → ATAC / ATAC → RNA) was 0.644 / 0.591 for the standard aggregation, 0.438 / 0.623 for the means and
> 0.660 / 0.651 for the square root; balanced accuracy (RNA → ATAC) was 0.507, 0.599 and 0.625, and macro-F1
> 0.508, 0.536 and 0.604. On this data set the square-root variant was thus more accurate than the standard
> aggregation in both directions, whereas the mean variant lowered RNA → ATAC accuracy. This is one data set
> and the variants were not selected or tuned on it; we did not change the default, describe the weighting
> explicitly in the Methods and report the variants in the Supplementary Material. The definition of
> guided-PLS in the software is unchanged.

### 1.7 Evaluation protocol, uncertainty and reproducibility [Reviewer 1 minor; Reviewer 2; Reviewer 3]

> For guided-PLS, Metadata-aggregated PCA, Harmony, Scanorama and Pamona, labels are transferred with k = 11
> nearest neighbours and majority vote in the respective embedding; for Seurat, RNA → ATAC labels are those of
> its anchor-based `TransferData` procedure (the same nearest-neighbour rule applied to Seurat's joint embedding
> gave 0.852 instead of 0.867 on PBMC and is reported separately). `TransferData` was run in the RNA → ATAC
> direction only; ATAC → RNA values for Seurat are from the nearest-neighbour rule in its joint embedding.
> We report both directions, balanced accuracy, macro-F1, ARI and NMI, and FOSCTTM where the two modalities are
> measured in the same nuclei. The 95% intervals given for PBMC are percentile intervals from 1,000 bootstrap
> resamples of the query cells; they describe the sampling variability of the accuracy for the fixed set of
> predictions and are not a donor-level uncertainty, which cannot be estimated from a single donor. For the
> bone-marrow analysis we show every scenario and the arithmetic mean within each of the five groups, together
> with the mean, range and sign counts of the differences between methods on identical scenarios. Because the
> scenarios share donors and sites and are not independent, we report no p-values and no confidence intervals
> across scenarios. All scripts take an explicit random seed, which is recorded with every result.

### 1.8 Why use guided-PLS rather than Seurat [Reviewer 3]

> Seurat's anchor-based transfer, which uses a gene-activity matrix to link ATAC peaks to genes, was more
> accurate than guided-PLS on the PBMC data (0.867 vs 0.644; Fig. 4), on the organogenesis data (germ-layer
> accuracy 0.862 vs 0.417; Fig. S6) and, as the group mean, in each of the five groups of bone-marrow scenarios
> (Fig. S7; it was higher than guided-PLS in 67 of the 70 individual scenarios). We do not claim otherwise.
> For context, the PBMC cell types were annotated on the RNA profiles (clustering and marker-gene scores) and
> carried over to the ATAC profiles of the same nuclei, and the lineage metadata given to guided-PLS are a
> five-category grouping of these cell types; the guide-only predictor (0.566) shows the accuracy obtainable
> from this grouping alone. Guided-PLS addresses the case in which no feature correspondence between the
> modalities is available or reliable and only sample-level metadata are shared; it requires neither a
> gene-activity model nor matched samples.

### 1.9 Organogenesis data: germ-layer scoring (Fig. S6) [to be attached to the relevant comment]

> While preparing the revision we found that the germ-layer accuracy of the organogenesis analysis had been
> computed with an incomplete conversion table. The ATAC data are distributed with a germ-layer annotation,
> but the RNA atlas is not; the germ layer of each RNA cell type had been assigned by a table written for the
> analysis that covered only 28 of the 67 cell types (4,798 of 10,000 RNA cells), so that every ATAC cell whose
> transferred label was one of the other 39 types was counted as an error for all methods. We replaced it by
> the cell-type grouping published by the authors of the RNA atlas with their analysis code (neuroectoderm,
> surface ectoderm, endoderm, mesoderm, extra-embryonic), fixed the table before re-scoring, and applied it to
> the unchanged predictions of the four methods. Two cell types were left unassigned and count as errors when
> predicted: neuromesodermal progenitors (306 RNA cells), which that table places in the neuroectoderm whereas
> the ATAC annotation lists the same cell type under mesoderm, and primordial germ cells (1 cell), which the
> table places in no germ layer. All 9,977 ATAC cells are in the denominator. Scoring the same predictions with
> the earlier and with the revised mapping, germ-layer accuracy changed from 0.267 to 0.417 for guided-PLS
> (developmental stage as metadata, two components), from 0.482 to 0.862 for Seurat, from 0.226 to 0.729 for
> Harmony and from 0.296 to 0.704 for Scanorama. (The value 0.271 in the original submission was obtained with
> the earlier mapping and all three returned components; with the two components that have non-zero singular
> values and the earlier mapping it is 0.267.) With the revised mapping guided-PLS is the least accurate of the
> four methods on this data set. The most frequent germ layer among RNA cells was mesoderm at each of the three
> developmental stages. Assigning the corresponding stage-wise majority label to ATAC cells yielded an accuracy
> of 0.650, compared with 0.417 for guided-PLS. We report this in Fig. S6 as a limitation.

---

## Part 2. 内部メモ(根拠と注意点)

### 0. 2026-12-22 の Part 1 改訂(何を変えたか)

根拠の表: `report/final_v131/tables/pbmc_values_for_response.csv`(PBMC の各数値のキー)、`pbmc_class_size_variants_valid_components.csv`、
`figS7_bmmc_class_means.csv`、`figS7_bmmc_differences_vs_gpls.csv`、`figS6_organogenesis_methods.csv`、`cost_measurement_scope.csv`。

| 節 | 変更 | 理由 |
|---|---|---|
| 1.1 | 「全手法で K − 1 成分」を削除し、「中心化した集約行列の階数は高々 K − 1、採用は各 fit の d_i/d_1 > 1e-8」に。逆方向 0.590 → 0.591(0.5913)、guide のみの逆方向 0.566 を追記。標準化の有無を明記。同一ライブラリ 2 群のシナリオ数を 7/11・8/11 に(旧「7 of 8」は別施設群の値で、文の対応がずれていた)。「QR では約 2 秒」の文を削除 | 成分数は仮定でなく特異値で決めている。時間は測定範囲の違う値を並べない(1.5 にまとめた) |
| 1.4 | 「+0.001, 95% CI [−0.009, +0.012]」と「PBMC の結果は同一核であることに依存しない」を削除。同一ライブラリ 2 群の平均が近い(0.649 / 0.650)という記述に。群ごとのシナリオ数 11/11/8/20/20 と 8 手法 × 70 を明記 | シナリオはドナー・施設を共有し独立でない。BMMC の群間比較から PBMC の対応付けの影響は結論できない |
| 1.5 | 時間・メモリを測定範囲つきの記述に(Pamona は埋め込みのみ・同時実行、gPLS は行列読み込みから出力まで)。倍率を示唆する「against」を削除 | 測定範囲が揃っていない |
| 1.6 | 粒度の値を有効成分に(0.32/0.40/0.61/0.83 → 0.360/0.475/0.644/0.832)。「5 カテゴリ以上で guide のみを上回る」を削除し、11・17 カテゴリは guide のみ 1.0(構成上)と明記。FOSCTTM は単調でないと明記。数値階数と effective rank を区別。クラスサイズ補正を有効成分 4 列の値に(旧文の 0.44 → 0.57–0.58、0.61 → 0.42 は 5 列の値) | 5 列の値は特異値 0 の成分を含む。sqrt 補正が標準より高かった事実を書き、既定は変えない |
| 1.7 | 「paired differences の bootstrap 区間」を削除。PBMC の bootstrap は固定した予測に対する区間でドナー水準の不確かさではないと明記。Seurat の順方向 = TransferData、逆方向 = 埋め込み kNN と明記 | 実装(`src/rev_evaluate.py`)と一致させた |
| 1.8 | 「all single-cell settings」を、確認した集計単位(PBMC、Organogenesis、BMMC 5 群の平均、70 シナリオ中 67)に限定。PBMC の注釈と guide の作り方の事実を追加 | BMMC では 3 シナリオで gPLS が Seurat 以上。Seurat に有利とは断定しない |
| 1.9(新規) | Fig. S6 の胚葉採点の訂正 | 対応表の不備(下記 0b) |
| 1.1、1.9(2 回目の修正) | 1.1: PBMC の guide のみ・aggrPCA は Fig. 4 の棒にないので「Results 本文」に(数値の出典は `report/final_v131/tables/fig4_pbmc_additional_comparisons.csv`。論文の表番号は未定のため書いていない)。1.9: “complete table” → “revised mapping”、0.267 → 0.417 は同じ 2 成分の予測を旧表・新表で採点した比較で初稿の 0.271(3 成分)とは別と明記、「stage は胚葉の情報をほとんど含まない」を削除、0.650 を stage ごとの RNA の最頻胚葉から導いた値として記述 | 未確定の 2 型が残るので “complete” ではない。情報量は今回の精度だけからは言えない |

クラスサイズ補正の値の由来: `gpls_classmean` / `gpls_classsqrt` は `src/rev_linear_methods.R` 内の再実装で、スコアは 2026-12-08 の実行のもの
(`output/revision/runs/PBMC_paired/g5/gpls_class*/`、5 列、base R の SVD)。**1.3.1 では再 fit していない**(パッケージの関数ではないため)。
今回は保存スコアの先頭 4 列(d_i/d_1 > 1e-8)を既存の評価スクリプト(k = 11、スコアは保存時点でモダリティ・成分ごとに標準化済み)で採点し直した。
`dims_sweep.csv` の r = 4 と一致(0.4375 / 0.6232、0.6599 / 0.6512)。再現: `python3 src/pbmc_reference_tables.py`。

### 0b. Fig. S6 の胚葉採点(1.9)

- RNA 側の `germ_layer` は配布メタデータの列ではなく、`src/merge_rna.R` に書かれた辞書(60 キー、うちデータに存在する名前は 28)で cell type から作った列だった。ATAC 側は配布メタデータの `Germ.layer`。
- 新しい表 `config/organogenesis_celltype_germ_layer.tsv`(版 1、sha256 は同名の `.version.json`)。出典は RNA atlas 著者のコード(ChengxiangQiu/tome_code、`help_code/mouse_celltype_group.txt`、群の定義は `help_code/create_map.py`)。予測や ATAC の頻度は使っていない。ATAC 側の名称体系は「同じ cell type 名が別の胚葉に入っていないか」の照合にだけ使い、食い違った 1 型は未確定にした。
- 1.9 の "published … with their analysis code" はこのコードリポジトリを指す。論文本文の表ではないので、引用の仕方(URL、commit)は投稿前に確認。
- 診断(図には不使用、`figS6_diagnostics_not_used.csv`): Neuromesodermal progenitors を Neuroectoderm にすると gPLS 0.434 / Seurat 0.865、Mesoderm にすると gPLS 0.422。順位は変わらない。
- gPLS 0.417 は 0.650 を下回る。不利な結果だが 1.9 に書いた。0.650 の導出: RNA の各 stage で、細胞ごとに改訂対応表で胚葉に直してから最頻値をとると、E8.5・E9.5・E10.5 とも Mesoderm(1,377 / 1,022 / 2,485 細胞)。それを同じ stage の ATAC 細胞に割り当てると 6,487 / 9,977。ATAC の正解は採点にだけ使う(`figS6_stage_majority_baseline.csv`)。「ATAC の正解で最大のクラスを返す」診断とは数値は同じだが導出が別。「stage ごとの最頻 cell type を後から胚葉に直す」規則とも別。

### 1. 最大の論点:Metadata-aggregated PCA に対する位置づけ(著者判断が必要)

- 実データでも sim と同じ結論。`aggpca_ls` は PBMC で gPLS と同等(RNA→ATAC 0.633 対 0.644/0.614、逆方向・balanced accuracy・FOSCTTM は上)、BMMC では全クラスで上(同一ライブラリ +0.02、別ライブラリ +0.10〜+0.12)。根拠:`tables/B_pbmc_methods.csv`、`A_donor_summary.csv`、`A_aggpca_vs_gpls.csv`。
- 後処理を揃えた 2×2(生スコア / モダリティ別 z-score)のどちらでも `aggpca_ls` ≥ gPLS(`RESULTS.md` §4)。「後処理の違いによる見かけの差」ではない。
- したがって 1.1 と 1.8 の最後の段落は「gPLS の方が高精度」とは書けない。選択肢は (a) aggregated PCA を同じ枠組みの一変種として本文に取り込み、枠組み(メタデータ誘導・特徴量対応不要)を主張する、(b) gPLS 固有の利点を別の評価軸で示す(未検証。現時点で裏付けデータなし)。**(b) を裏付けなしに書かないこと。**
- gPLS が上回った条件は PBMC の細かい guide(17 カテゴリ:0.955 対 0.905)と BMMC 22 カテゴリ(0.985 対 0.952)のみ。いずれも guide が評価ラベルそのもの/その親で、guide のみで 1.000 になる条件なので、優位性の根拠としては弱い。

### 2. guided-CCA(1.2)

- 記述の根拠はすべて sim リポジトリ(11 節の「guided-CCA の説明に使える根拠」、4.1/4.4/4.5 節)。数値(0.73 / 0.99、526 秒・4.2 GB、1.7 秒、0.2 秒)は投稿前に sim の表と照合すること。
- 「chance-level」はパッケージ v1.2.1 の `sumcor=TRUE` をそのまま使った場合。v1.2.0 は実行時エラーで停止する。Response では「naive selection」と表現し、パッケージの不具合である旨をどこまで書くかは要判断(パッケージ側を直すかどうかと連動)。
- 「there is no principled, label-free way to choose λ」は sim で「λ は評価ラベルで選ばず全水準を報告した」ことに基づく表現。一般的な CV 等による選択を試したわけではないので、強すぎると感じたら「we did not find …」に弱める。
- 本リポジトリには 12/8 に実行した PC 空間版 `gcca`(独自派生、PBMC 0.528、BMMC 0.571〜0.382)が残っている。パッケージの定式化とは別物なので Response では引用しない方針。結果とコードは保存(`tables/archive/gcca_all_metrics.csv`、`src/rev_linear_methods.R`)。ワークフローの実行対象からは外してあり、比較表・図には含まれない。
- 「Reviewer 2 は候補として例示しただけ」という点は回答文には直接書いていない(査読者に対して言う内容ではないため)。必要なら冒頭に "among the comparators the reviewer suggested as examples" 程度を足す。

### 3. Multi-block PLS(1.3)

- 等価性の根拠:sim `docs/revision_methods_formulation.md` 1 節(gPLS は `M = Ḡ₁ᵀ Ḡ₂` の SVD、`Ḡ_m` はカテゴリ和を列標準化した K × p 行列)と 3.1 節。2 ブロック PLS(PLS-SVD)をカテゴリ集約行列 `A₁, A₂` に適用すると `A₁ᵀA₂` の SVD になる。
- 厳密には、gPLS は集約前の行標準化と集約後の列標準化を含むので「同一」ではなく「同じ計算に前処理が加わったもの」。回答文は "equivalent, or very close" としている。deflation を伴う多成分 PLS(NIPALS)では第 2 成分以降が SVD 解と一致しないので、「定式化によっては」の但し書きを外さないこと。
- どの査読者のどのコメントに対応するかは決定レターで要確認(見出しは仮)。

### 4. ドナー(1.4)

- PBMC が単一ドナー・同一核であることは 10x のデータ説明とバーコードで確認済み(`DESIGN.md` §0)。
- 「donor identity alone ではない」の根拠:同一ドナー・別施設 −0.16、別ドナー・同施設 −0.18(`A_donor_paired_diff.csv`)。ドナー効果と組成・ライブラリ効果は分離していない、とまでしか言えない。
- BMMC は骨髄であり PBMC ではない。ラベルはデータ提供者のアノテーション。絶対値の PBMC との比較は不可。
- 別ライブラリ条件で gPLS が guide のみを下回る点は不利な結果だが、隠さず記載している。balanced accuracy では gPLS が guide のみと同等以上(0.31〜0.35 対 0.30)である点は補足に使える。

### 5. Pamona(1.5)

- 実際に実行した(`src/rev_pamona.py`、Pamona 0.1.0 無改変、torch/umap は評価・可視化用 import のみスタブ)。prior の与え方、γ、サブサンプル、内部 seed(666 固定)は `DESIGN.md` に記載。
- PBMC 全 10,000 細胞では実行していない(O(n³))。「on a subset」と明記済み。 [2026-12-22: 全 10,000 核で実行済み(0.679)。1.5 は全数の値を主にしている。]
- PBMC では Pamona(prior あり)が gPLS より高い。これも不利な結果。

### 6. 粒度・不均衡(1.6)

- 数値は `D_granularity.csv`、`D_imbalance.csv`、`rank_spectrum.csv`。0.32 / 0.40 / 0.61 / 0.83 は既存定義(全 K 成分)の値。K−1 成分では 0.36 / 0.48 / 0.64 / 0.83。本文で K−1 を採用するなら数値を差し替える。 [2026-12-22: 有効成分(d_i/d_1 > 1e-8)を採用し、1.6 を 0.360 / 0.475 / 0.644 / 0.832 に差し替え済み。]
- class-size 正規化版は実験側の再実装で、パッケージは変更していない。

### 7. 未対応・本リポジトリの範囲外

- 図・表番号([Figure X] 等)、本文の改訂、最終的な位置づけの文言。
- R1 の導出・スコア定義、空間データ、bulk、JIVE / LMF / MOCSS(他リポジトリまたは対象外)。
- Zenodo DOI、alt-text。
- 複数 seed での反復(現状 seed 42 のみ)。
