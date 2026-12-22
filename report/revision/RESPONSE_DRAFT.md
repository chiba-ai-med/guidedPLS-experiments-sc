# Response to Reviewers — draft for the single-cell benchmark (BIOINF-2026-2613)

Draft of 2026-12-09. Part 1 is English text for the response letter (single-cell items and the comparator
policy only). Part 2 is internal (Japanese): evidence for each sentence and cautions.
Numbers: `report/revision/tables/`; details: `RESULTS.md`. Simulation numbers are quoted from
`guidedPLS-experiments-sim/docs/revision_simulation_summary.md` and must be re-checked against that repository
before submission. Reviewer / comment numbers in brackets are to be confirmed against the decision letter.

---

## Part 1. Draft responses (English)

### 1.1 Metadata-only baselines and Metadata-aggregated PCA [Reviewer 2: metadata-only baseline]

> We thank the reviewer for this suggestion. We added three baselines that receive exactly the same inputs as
> guided-PLS (the same preprocessed feature matrices and the same metadata labels for both modalities) and no
> feature correspondence:
> (i) a *guide-only* predictor that assigns to each query cell the most frequent reference cell type within its
> metadata category, using no molecular features;
> (ii) *Metadata-aggregated PCA*, in which the per-category mean profiles of each modality are centred across
> categories, scaled to unit Frobenius norm per modality, concatenated and decomposed by SVD, and cells are
> projected with the modality-specific blocks of the loadings; and
> (iii) *Metadata-aggregated PCA (LS)*, which differs only in using a least-squares projection so that the
> category centroids of the two modalities coincide exactly.
> The number of components is K − 1 for K metadata categories for all methods.
>
> On the PBMC multiome data (broad-lineage guide, 5 categories; 11 cell types evaluated), label-transfer accuracy
> (RNA → ATAC, k = 11) was 0.566 for the guide-only predictor, 0.644 for guided-PLS (K − 1 components; the
> originally reported value with the numerically null K-th component was 0.616, see our response on the rank of the guided matrix),
> 0.611 for Metadata-aggregated PCA and 0.633 for Metadata-aggregated PCA (LS). In the reverse direction
> (ATAC → RNA) the values were 0.590 (guided-PLS), 0.656 and 0.639 (aggregated PCA and its LS variant).
> On the bone-marrow multiome data used for the cross-donor analysis (below), Metadata-aggregated PCA (LS) was
> more accurate than guided-PLS in every setting, by 0.02 when both modalities came from the same library and by
> 0.10–0.12 when they came from different libraries or donors (higher in 7 of 8, 17 of 20 and 18 of 20 scenario
> pairs; the scenarios share donors and sites, so we report these counts and no test). With the QR-based solver
> both methods take about 2 s per scenario.
>
> We therefore no longer claim that guided-PLS is more accurate than simpler metadata-driven baselines. The
> revised manuscript reports these baselines next to guided-PLS in [Figure X / Table X], states that a large part
> of the accuracy is attributable to the metadata itself, and describes guided-PLS as one of a family of
> metadata-guided linear integration methods that require no feature correspondence. [POSITIONING TO BE DECIDED
> BY THE AUTHORS — see Part 2, item 1.]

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
> and constructed 70 scenarios in which RNA and ATAC are taken from (a) the same nuclei, (b) disjoint
> nuclei of the same library, (c) the same donor processed at another site, (d) another donor at the same site,
> and (e) another donor at another site (2,000 nuclei per modality; a 6-lineage guide; 22 annotated cell types).
>
> Using disjoint nuclei of the same library did not change the accuracy of guided-PLS (difference +0.001,
> 95% CI [−0.009, +0.012]), so the PBMC result does not depend on the two modalities being measured in the same
> nuclei. Across libraries, however, accuracy decreased for all methods, and more for guided-PLS (from 0.65 to
> 0.48 for another site or another donor and to 0.40 for another donor at another site) than for Seurat
> (0.76 → 0.67 / 0.61 / 0.55); in these settings guided-PLS was below the guide-only predictor
> (0.56 / 0.56 / 0.49), whereas Metadata-aggregated PCA (LS) remained at or slightly above it
> (0.58 / 0.58 / 0.52). The decrease was similar for another site of the same donor and for another donor at the
> same site, so it reflects library, site and cell-composition differences and not donor identity alone. We
> report these results in [Figure X] and discuss them as a limitation.

### 1.5 Pamona [Reviewer 2]

> We ran Pamona (v0.1.0, unmodified) on the same preprocessed data (30 principal components per modality),
> supplying the same metadata as its prior (disagreement matrix; γ = 0.5 for cell pairs sharing a category), and
> also without a prior. On all 10,000 + 10,000 PBMC nuclei Pamona with the metadata prior reached 0.679
> [0.669, 0.688], higher than guided-PLS (0.644) and lower than Seurat (0.867); without the prior it was 0.600.
> Pamona needs dense n × n matrices: the embedding step alone took 1,595 s and 19.8 GB, against 47 s and 2.8 GB
> for the whole guided-PLS job. (On an earlier random subset of 3,000 cells per modality the values were 0.767
> for Pamona with the prior, 0.629 for guided-PLS and 0.835 for Seurat.) On the bone-marrow scenarios (2,000 cells per modality,
> no subsampling) Pamona with the prior was comparable to guided-PLS within a library (0.60–0.61 vs 0.65) and
> lower across libraries (0.41 / 0.41 / 0.33 vs 0.48 / 0.48 / 0.40).

### 1.6 Metadata granularity, rank and class imbalance [Reviewer 1; Reviewer 2: class-size normalisation]

> For a one-hot metadata matrix with K categories the guided cross-association matrix has rank K − 1; the K-th
> component returned by the software has a numerically zero singular value and an arbitrary direction, and we
> now use K − 1 components. We varied the granularity of the metadata on PBMC (2, 3, 5, 7, 11 and 17 categories)
> and on bone marrow (3, 6, 10 and 22). The singular values decay quickly (with 5 categories the third and
> fourth are 5.5% and 1.2% of the first) and the effective rank increases only from 1.0 to 3.2 between 2 and 17
> categories. Accuracy increases with granularity (0.32, 0.40, 0.61, 0.83 for 2, 3, 5, 7 categories), but so
> does the accuracy of the guide-only predictor (0.43, 0.52, 0.57, 0.72); guided-PLS exceeds it only from five
> categories upwards. A label-free measure of cell-level alignment (FOSCTTM) also improves with granularity.
>
> Regarding class size: the implementation aggregates per-category sums, so each category is weighted by the
> product of its sizes in the two modalities. On PBMC (category sizes 23 to 5,137) the two largest categories
> dominate the leading components. Normalising by category size (means) or by its square root flattens the
> spectrum and raises balanced accuracy (0.44 → 0.57–0.58) but mean-normalisation lowers overall accuracy
> (0.61 → 0.42); neither is uniformly better. We describe the weighting explicitly in the Methods and report the
> normalised variants in [Supplementary Table X]. The definition of guided-PLS in the software is unchanged.

### 1.7 Evaluation protocol, uncertainty and reproducibility [Reviewer 1 minor; Reviewer 2; Reviewer 3]

> Label transfer uses k = 11 nearest neighbours with majority vote. We now report both directions (RNA → ATAC
> and ATAC → RNA), balanced accuracy, macro-F1, ARI and NMI, and FOSCTTM where the two modalities are measured
> in the same nuclei. Uncertainty is given as bootstrap 95% confidence intervals over query cells (1,000
> resamples) and, for the bone-marrow analysis, as the mean and standard deviation over scenarios and bootstrap
> intervals of paired differences between methods on identical scenarios. We do not report p-values for the
> bone-marrow scenarios because they share batches and are not independent. All scripts take an explicit random
> seed, which is recorded with every result.

### 1.8 Why use guided-PLS rather than Seurat [Reviewer 3]

> Seurat's anchor-based transfer, which uses a gene-activity matrix to link ATAC peaks to genes, was more
> accurate than guided-PLS in all single-cell settings we tested (e.g. 0.867 vs 0.644 on PBMC). We do not claim
> otherwise. Guided-PLS addresses the case in which no feature correspondence between the modalities is
> available or reliable and only sample-level metadata are shared; it requires neither a gene-activity model nor
> matched samples. [TO BE ALIGNED WITH THE FINAL POSITIONING — see Part 2, item 1.]

---

## Part 2. 内部メモ(根拠と注意点)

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
- PBMC 全 10,000 細胞では実行していない(O(n³))。「on a subset」と明記済み。
- PBMC では Pamona(prior あり)が gPLS より高い。これも不利な結果。

### 6. 粒度・不均衡(1.6)

- 数値は `D_granularity.csv`、`D_imbalance.csv`、`rank_spectrum.csv`。0.32 / 0.40 / 0.61 / 0.83 は既存定義(全 K 成分)の値。K−1 成分では 0.36 / 0.48 / 0.64 / 0.83。本文で K−1 を採用するなら数値を差し替える。
- class-size 正規化版は実験側の再実装で、パッケージは変更していない。

### 7. 未対応・本リポジトリの範囲外

- 図・表番号([Figure X] 等)、本文の改訂、最終的な位置づけの文言。
- R1 の導出・スコア定義、空間データ、bulk、JIVE / LMF / MOCSS(他リポジトリまたは対象外)。
- Zenodo DOI、alt-text。
- 複数 seed での反復(現状 seed 42 のみ)。
