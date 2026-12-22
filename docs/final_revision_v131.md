# シングルセルの Fig. 4・S6・S7 最終版(BIOINF-2026-2613 改訂)

作成日: 2026-12-22。開始時点の commit: `9ff41154e022dbeb4a38a7cff8c5e81538fe6ddc`(`main` = `origin/main`)。
このファイルの成果物は commit していない。

## 1. 何を作ったか

| 論文の図 | データ | 内容 |
|---|---|---|
| Fig. 4 | PBMC 10x Multiome(10,000 核、単一ドナー) | 5 手法(gPLS, Seurat, Harmony, Scanorama, Pamona)の UMAP、精度、時間、メモリ |
| Fig. S6 | Organogenesis(RNA 10,000 細胞、ATAC 9,977 細胞) | 4 手法の UMAP、germ layer 精度、時間、メモリ、germ layer 別 F1 |
| Fig. S7(新規) | BMMC multiome(8 ドナー、4 施設、70 シナリオ) | RNA と ATAC の由来が同じか別かで分けた 5 条件の精度、8 手法 |

guided-PLS はすべて **有効成分のみ** を使う。guide が K カテゴリのとき `guidedPLS()` は K 成分を返すが、
最後の成分は特異値が数値的に 0 で向きが決まらない(ソルバーや BLAS で変わる)。
特異値 d_i が d_i / d_1 > 1e-8 を満たす成分だけを使い、両モダリティで同じ列を選ぶ。
PBMC は 5 成分中 4、Organogenesis(guide = stage)は 3 成分中 2。成分数は特異値から決めており、「カテゴリ数 − 1」とは仮定していない。

## 2. 採用する図と数値

### Fig. 4(PBMC)— `plot/Figures/main/`

| ファイル(PNG 300 dpi と PDF) | 内容 |
|---|---|
| `Fig4a_pbmc_method_umap` | 3 行(モダリティ / coarse-grained cell type = guide / cell type)× 5 手法。点のみ・透過背景(従来と同じ) |
| `Fig4b_pbmc_method_accuracy` / `_time` / `_memory` | 棒グラフ 3 枚。縦軸「Label transfer accuracy」 |
| `Fig4_method_legend` | 手法の色と、各手法のラベル予測方法、時間・メモリの測定範囲の注記 |
| `Fig4_umap_legend_modality` / `_coarse_celltype` / `_celltype` | UMAP の凡例 |
| `Fig4_pbmc_composite` | 上記を 1 枚に並べた確認用(パネル記号 a / b、手法名入り) |

| 手法 | Label transfer accuracy(RNA→ATAC、11 cell types)[95% CI] | 予測方法 | 時間 | メモリ |
|---|---|---|---|---|
| gPLS(4 成分) | **0.6439** [0.6348, 0.6531] | 潜在空間で kNN(k = 11) | 47.4 秒 | 2.82 GB |
| Seurat | 0.8666 [0.8600, 0.8727] | TransferData | 96.8 秒 ‡ | 7.74 GB ‡ |
| Harmony | 0.3167 [0.3074, 0.3258] | 埋め込みで kNN(k = 11) | 61.1 秒 ‡ | 8.34 GB ‡ |
| Scanorama | 0.4763 [0.4664, 0.4864] | 埋め込みで kNN(k = 11) | 85.2 秒 ‡ | 5.72 GB ‡ |
| Pamona(guide を prior、全 10,000 核) | 0.6790 [0.6694, 0.6882] | 埋め込みで kNN(k = 11) | 1,595 秒 † | 19.84 GB † |

- 無印(gPLS): ジョブ全体(読み込み・fit・成分選択・kNN・書き出し)、1 スレッド、3 回の中央値。
- ‡: ジョブ全体、2026-06-01 の Snakemake `benchmark:` の 1 回の値。再測定していない。
- †: 埋め込み計算のみ(PCA とラベル予測を含まない)、4 スレッド、prior なしの実行と同時に 1 回。
- 測定範囲と測定時期が揃っていないので、速度の順位や倍率は主張できない。言えるのは桁の違い(Pamona は埋め込みだけで約 27 分・約 20 GB)まで。

追加の比較(`report/final_v131/tables/fig4_pbmc_additional_comparisons.csv`、同じ細胞・同じ向き):

| 比較 | 精度 |
|---|---|
| guide のみ(guide カテゴリ内の最頻 cell type、特徴量なし) | 0.5660 |
| aggrPCA(unit) / aggrPCA(LS) | 0.6114 / 0.6334 |
| Pamona、prior なし(全数) | 0.6002 |
| Seurat の埋め込みで kNN(TransferData の代わり) | 0.8515 |
| guided-PLS を ATAC の Gene Activity に適用(4 成分) | 0.5459 |
| (参考・不採用)guided-PLS 全 5 成分 | 0.6095(コンテナ)/ 0.6161(conda 環境)|

3,000 核サブセットの旧 Pamona 比較(Pamona 0.767、gPLS 0.629、Seurat 0.835)は別表 `pbmc_pamona_subset_3000.csv` に分けてある。

PBMC の予測に依存する補足図(`plot/Figures/supplementary/PBMC/`、新規ファイル):
`FigS3_pbmc_alluvial_{gpls,pamona}`、`FigS4_pbmc_confusion_{gpls,pamona}`、`FigS5_pbmc_per_class_f1_heatmap`(5 手法 × 11 cell types)。
いずれも Fig. 4b と同じ予測ラベルから描いている。Seurat / Harmony / Scanorama の S3・S4 は予測が変わらないので既存の ZIP のものがそのまま使える。
既存 ZIP 内の gPLS の図は全 5 成分(v1.2.0)の旧版。

### Fig. S6(Organogenesis)— `plot/Figures/supplementary/Organogenesis/`

`FigS6_organogenesis_method_umap`、`_method_accuracy`、`_method_time`、`_method_memory`、`_per_class_f1_heatmap`、
`_method_legend`、`_umap_legend_{modality,stage,germlayer}`、`_composite`。

guide = stage(3 カテゴリ)、評価 = germ layer。予測された cell type を、RNA 側でその cell type に最も多い germ layer に置き換え、
ATAC の germ layer 注釈と比べる(`src/build_org_fig4.R` と同じ規則)。分母は ATAC 全 9,977 細胞、除外 0。

| 手法 | Germ-layer accuracy | 正解数 / 分母 | "Unknown" と予測された数 | 時間 | メモリ |
|---|---|---|---|---|---|
| gPLS(2 成分) | **0.2668** | 2,662 / 9,977 | 4,139 | 34.2 秒 | 2.19 GB |
| Seurat | 0.4818 | 4,807 / 9,977 | 4,685 | 89.3 秒 ‡ | 8.25 GB ‡ |
| Harmony | 0.2258 | 2,253 / 9,977 | 7,238 | 59.1 秒 ‡ | 7.43 GB ‡ |
| Scanorama | 0.2959 | 2,952 / 9,977 | 6,867 | 87.4 秒 ‡ | 6.45 GB ‡ |

- RNA 側の germ layer には "Unknown"(5,202 細胞)があり、"Unknown" に対応する cell type を予測された細胞は誤りに数えている(ATAC 側の正解に "Unknown" はない)。全手法に同じ規則。
- 対応表は `figS6_celltype_to_germ_layer_map.csv`。

### Fig. S7(BMMC)— `plot/Figures/supplementary/BMMC/FigS7_bmmc_accuracy_by_scenario_class`

RNA→ATAC の label transfer accuracy。点 = シナリオ、黒い横棒と数値 = 条件内の算術平均。guide は 6 カテゴリ、各シナリオ 2,000 + 2,000 核。全手法で欠損 0。

| 条件(シナリオ数) | gPLS | aggrPCA(unit) | aggrPCA(LS) | guide のみ | Seurat | Harmony | Scanorama | Pamona |
|---|---|---|---|---|---|---|---|---|
| 同一細胞(11) | 0.649 | 0.645 | 0.672 | 0.618 | 0.763 | 0.552 | 0.539 | 0.609 |
| 同一ドナー・同一施設(11) | 0.650 | 0.635 | 0.670 | 0.617 | 0.756 | 0.529 | 0.515 | 0.600 |
| 同一ドナー・別施設(8) | 0.478 | 0.563 | 0.581 | 0.559 | 0.673 | 0.521 | 0.432 | 0.409 |
| 別ドナー・同一施設(20) | 0.479 | 0.530 | 0.579 | 0.561 | 0.613 | 0.490 | 0.466 | 0.408 |
| 別ドナー・別施設(20) | 0.397 | 0.504 | 0.517 | 0.491 | 0.552 | 0.424 | 0.387 | 0.325 |

- ライブラリが別になる 3 条件では gPLS は guide のみを下回る(差 −0.08 〜 −0.09)。aggrPCA(LS)は guide のみ以上。Seurat は全条件で最も高い。この低下は図と本文に残す。
- シナリオはドナーと施設を共有するので独立な反復ではない。検定はしていない。有効成分の gPLS との差は、同じシナリオ同士の差の平均・最小・最大・符号の数として `figS7_bmmc_differences_vs_gpls.csv` に置いた(例: aggrPCA(LS) − gPLS は別ライブラリ 3 条件で +0.104 / +0.100 / +0.120、高いシナリオが 7/8、17/20、18/20)。
- 70 件をまとめた中央値(旧 0.515)は主結果に使わない。
- 時間とメモリは条件別の中央値を `figS7_bmmc_class_means.csv` に入れた(図にはしていない)。gPLS 約 2.2〜2.3 秒・0.3 GB、aggrPCA(LS)約 1.9〜2.0 秒・0.2 GB、Seurat 約 23〜28 秒、Pamona 約 60〜99 秒。並列実行中の Snakemake `benchmark:` 値で、gPLS と aggrPCA は 12/22 の 1.3.1 実行、他は 12/8〜9 の実行。目安にとどまる。

## 3. 旧値から新値への対応

| 項目 | 旧値(条件) | 新値 | 変わった理由 |
|---|---|---|---|
| PBMC gPLS 精度 | 0.616(初稿、v1.2.0、全 5 成分)/ 0.610(`_v1.3.1` パネル、全 5 成分) | 0.644 | 特異値 0 の成分を除いた。全成分の値は向きが任意の成分に左右され、環境で 0.610〜0.616 と動く。有効成分の値は conda 環境とコンテナでラベル単位まで一致 |
| PBMC gPLS 時間 / メモリ | 108 秒 / 4.25 GB(v1.2.0)、48.8 秒 / 2.82 GB(1.3.1、全 5 成分ジョブ) | 47.4 秒 / 2.82 GB | 1.3.1 の QR ソルバー。4 成分ジョブとして測り直した |
| Organogenesis gPLS germ-layer 精度 | 0.271(v1.2.0、全 3 成分)/ 0.280(1.3.1、全 3 成分) | 0.267 | 同上(3 成分中 2) |
| Organogenesis gPLS 時間 / メモリ | 137 秒 / 5.22 GB(v1.2.0) | 34.2 秒 / 2.19 GB | 同上 |
| BMMC gPLS | 70 件の中央値 0.515(全成分) | 条件別平均 0.649 / 0.650 / 0.478 / 0.479 / 0.397 | 条件を混ぜた 1 つの値では別ライブラリでの低下が見えない |
| Pamona(PBMC) | 0.767(3,000 核サブセット) | 0.679(全 10,000 核) | 全数で実行した。図は全数の値 |
| guide のみの水準 | 「約 0.30」(`paper_takeaway.md` の推定) | 0.566(実測) | 推定が誤っていた |
| aggrPCA の計算時間 | 「gPLS の約 1/13」(v1.2.0 の SVD との比較) | BMMC で両者とも約 2 秒 | QR ソルバーで gPLS が速くなり、差がなくなった |

使ってはいけない値: 0.2801(Organogenesis 全 3 成分の germ-layer 精度)、0.0278(2 成分の **cell type** 精度。germ-layer 精度ではない)、stage+germlayer guide の値、5 成分や 3,000 核サブセットの CI。

QR ソルバーの根拠は Fig. 4b の実行時間とは別の測定: 同一環境での fit 関数の中央値(`report/v1.3.1/benchmark/bench_summary.csv`)で PBMC 32.836 → 1.213 秒、BMMC 26.656 → 0.228 秒。

## 4. 再計算したもの / 再利用したもの

| 対象 | 扱い |
|---|---|
| PBMC・Organogenesis の guided-PLS(fit、成分選択、kNN) | **再計算**(`src/final_gpls_rank.R`) |
| 上記の時間・メモリ | **再測定**(`workflow/final_timing.sh`、3 回) |
| UMAP(全手法) | 既存の埋め込みから **再計算**(設定は従来と同じ: uwot、近傍 30、min_dist 0.3、cosine、seed 42) |
| PBMC の CI(gPLS) | 新しい予測ラベルに既存の `src/rev_evaluate.py`(bootstrap 1,000 回、seed 42)を適用 |
| Seurat / Harmony / Scanorama の予測・埋め込み・時間・メモリ | 再利用(細胞 ID と注釈が一致することを確認) |
| Pamona 全数の埋め込みと時間・メモリ | 再利用(`output/pamona_full/`、12/22 実行)。予測ラベルは埋め込みから kNN で再計算し、既存の精度と一致 |
| BMMC 70 シナリオ × 8 手法 | 再利用(`report/v1.3.1/revision/tables/`)。条件別に集計し直した |
| aggrPCA、guide のみ、Gene Activity | 再利用(同上) |

追加の seed 探索や閾値の調整はしていない。guided-PLS の fit と kNN は乱数を使わない(seed は UMAP の 42 と bootstrap の 42 のみ)。

## 5. 実行環境

- R 4.5.1、OpenBLAS 0.3.30(conda env `r-guidedpls`)。guidedPLS **1.3.1** は `envs/Rlib-guidedPLS-1.3.1` から読み込み(`GUIDEDPLS_LIB`)、ソルバーは **qr**(実行ログの表示で確認)。読み込みパス・バージョン・ソルバー・特異値・使用列・細胞数・ID の md5・標準化・kNN の設定は各出力の `selection.json` に記録。
- 共有環境は更新していない。全件再実行もしていない。
- 時間測定: 2026-12-22 16:56〜17:00、他の計算ジョブなし(load average 約 1.0)、1 スレッド、PBMC と Organogenesis を交互に 3 回、`/usr/bin/time` の経過時間と最大 RSS、中央値。内訳(PBMC / Organogenesis): 読み込み 41.7 / 29.1 秒、fit 1.5 / 1.0 秒、成分選択 + 標準化 + kNN 1.5 / 1.5 秒、書き出し 0.2 / 0.2 秒。時間の大半は `.mtx` の読み込み。
- 1 回目の測定(16:30〜、他セッションのジョブで load 2.6〜12)は `output/final_v131/timing/gpls_rank_job_times_first_run_under_load.csv` に分けてあり、図表には使っていない。

## 6. 再現コマンド

```bash
export PATH=<r-guidedpls env の bin>:$PATH
export GUIDEDPLS_LIB=$PWD/envs/Rlib-guidedPLS-1.3.1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

Rscript tests/test_final_rank.R                      # 小さい既知解のテスト
Rscript src/final_gpls_rank.R output/PBMC/guidedpls_input/germlayer output/PBMC/preprocess output/final_v131/PBMC/guidedpls/germlayer 11
Rscript src/final_gpls_rank.R output/Organogenesis/guidedpls_input/stage output/Organogenesis/preprocess output/final_v131/Organogenesis/guidedpls/stage 11
bash workflow/final_timing.sh 3                      # 他のジョブがないときに
python3 src/final_tables.py                          # report/final_v131/tables/*.csv
python3 tests/check_final_results.py                 # 独立な検算 -> report/final_v131/verification.csv
Rscript src/final_figures.R all                      # 図(fig4 / pbmc_supp / figS6 / figS7 を個別指定も可)
```

前提: 既存の `output/{PBMC,Organogenesis}/`(前処理、比較手法)、`output/pamona_full/`、`report/v1.3.1/revision/tables/`、`report/revision/pamona_full/`。
Snakemake のルールには組み込んでいない(直接実行)。

## 7. テストと検算

- `tests/test_final_rank.R`: 全項目合格。選択規則(特異値 0 が 2 つある場合、境界値を含む)、先頭特異値 0・非有限値・並び順の異常でエラー、行 ID の入れ替え・長さ違い・重複の検出、既知解の一致、**特異値 0 の列だけを変えても使用列・近傍・予測が変わらない**こと、全列を使う版では近傍が変わる(=取り違えを検出できる)こと、参照行を入れ替えると予測が変わること、定数列でエラー。
- `tests/check_final_results.py`: **54 項目合格、不合格 0**(`report/final_v131/verification.csv`)。R と独立に numpy の総当たり kNN で予測を作り直して照合。主な内容:
  - PBMC: 有効成分のラベルが改訂解析の `gpls_rank` と **ラベル単位・混同行列とも一致**。conda 環境の fit とコンテナの fit で有効成分のラベルは完全一致(全成分のラベルは一致しない)。
  - 差が最初に生じる段階: fit の特異値と有効成分のスコアは一致し、違いは「どの列を kNN に渡すか」で生じる(PBMC では 10,000 中 1,884 細胞の予測が全成分版と異なる)。
  - Organogenesis: 同じ採点規則で旧値(0.2801、0.2706)を再現したうえで、2 成分の値を計算。
  - BMMC: 条件別平均を 560 個の実行別 metrics から再集計して一致、gPLS は 70 シナリオすべてでスコアから予測し直して一致。
  - 依頼文の照合用の値とはすべて一致(差 6e-5 以内)。値はスクリプトに直書きしていない(照合は検算側だけ)。
- 図は全部開いて、ラベル・凡例・単位・数値を元の表と目視で照合した。

実行していない検証: Seurat / Harmony / Scanorama のジョブの再実行と時間の再測定、Pamona 全数の再実行、複数 seed での反復(BMMC のシナリオ抽出は seed 42 のみ)。

## 8. 置き換え用の英文(最小限)

### Methods

> **Number of components.** For metadata with K categories the guided cross-association matrix has rank at most K − 1, and the last component returned by `guidedPLS()` has a numerically zero singular value and an arbitrary direction. We therefore kept the components whose singular value d_i satisfied d_i / d_1 > 10⁻⁸ (four of five for the PBMC data, two of three for the organogenesis data) and used the same components for both modalities in all downstream steps (standardisation, nearest-neighbour search and UMAP).

> **Label transfer.** For guided-PLS, Harmony, Scanorama and Pamona, each ATAC cell received the majority cell-type label of its k = 11 nearest RNA cells (Euclidean distance) in the respective embedding; for guided-PLS the scores were standardised per modality and component beforehand. For Seurat we used its anchor-based `TransferData` procedure. Accuracy is the fraction of ATAC cells whose transferred label equals their annotated label; 95% confidence intervals are percentile intervals from 1,000 bootstrap resamples of the ATAC cells.

> **Pamona.** Pamona (v0.1.0) was run on 30 principal components per modality for all 10,000 + 10,000 PBMC nuclei, with the metadata supplied as a prior (γ = 0.5 for cell pairs sharing a category).

> **Bone-marrow scenarios.** From the BMMC multiome data (8 donors, 4 sites) we formed 70 scenarios, each pairing 2,000 RNA and 2,000 ATAC nuclei, in five groups: the same nuclei (n = 11), different nuclei of the same donor and site (n = 11), the same donor at another site (n = 8), another donor at the same site (n = 20) and another donor at another site (n = 20). Scenarios share donors and sites and are not independent; we report the per-scenario values and their arithmetic mean within each group and do not test differences between methods.

> **Computational cost.** Wall time and peak memory of guided-PLS are those of the whole job (reading the matrices, fitting, selecting components, label transfer and writing the output) on one thread, as the median of three runs. For Seurat, Harmony and Scanorama they are single earlier measurements of the whole job, and for Pamona they cover the embedding step only; the values therefore indicate the order of magnitude and are not a like-for-like ranking.

### Results

> On the PBMC data, guided-PLS with the coarse lineage metadata (five categories, four components) transferred the 11 cell-type labels from RNA to ATAC with an accuracy of 0.644 (95% CI 0.635–0.653), compared with 0.867 for Seurat, 0.317 for Harmony, 0.476 for Scanorama and 0.679 for Pamona given the same metadata as a prior (Fig. 4). A predictor that uses the metadata alone, assigning the most frequent cell type of each category, reached 0.566, and Metadata-aggregated PCA reached 0.611 (unit projection) and 0.633 (least-squares projection). The whole guided-PLS job took 47 s and 2.8 GB, whereas the embedding step of Pamona alone took 1,595 s and 19.8 GB.

> On the organogenesis data, with developmental stage as the metadata (three categories, two components), germ-layer accuracy was 0.267 for guided-PLS, 0.482 for Seurat, 0.226 for Harmony and 0.296 for Scanorama (Fig. S6).

> On the bone-marrow data, guided-PLS reached a mean accuracy of 0.65 when RNA and ATAC came from the same library (same nuclei, or different nuclei of the same donor and site), above the metadata-only predictor (0.62). When they came from different libraries, its accuracy decreased to 0.48 (same donor at another site), 0.48 (another donor at the same site) and 0.40 (another donor at another site), below the metadata-only predictor (0.56, 0.56 and 0.49). Metadata-aggregated PCA with the least-squares projection stayed at or above the metadata-only predictor in all five groups (0.67, 0.67, 0.58, 0.58 and 0.52), and Seurat was the most accurate throughout (0.76, 0.76, 0.67, 0.61 and 0.55) (Fig. S7).

### Captions

> **Fig. 4. Integration of single-cell RNA and ATAC profiles of PBMCs.** (a) UMAP of the embeddings of guided-PLS (gPLS; four components), Seurat, Harmony, Scanorama and Pamona (metadata as prior) for 10,000 RNA and 10,000 ATAC profiles, coloured by modality (top), by coarse-grained cell type, which is the metadata given to gPLS and Pamona (middle), and by cell type (bottom). (b) Label transfer accuracy from RNA to ATAC for the 11 cell types, wall time and peak memory. Labels were transferred with `TransferData` for Seurat and with k-nearest neighbours (k = 11) in the embedding for the other methods. Time and memory: gPLS, whole job, median of three runs; ‡ whole job, a single earlier run; † embedding step only (principal component analysis and label transfer not included).

> **Fig. S6. Integration of single-cell RNA and ATAC profiles of mouse organogenesis.** (a) UMAP of the embeddings of gPLS (metadata: developmental stage; two components), Seurat, Harmony and Scanorama for 10,000 RNA and 9,977 ATAC cells, coloured by modality, stage and germ layer. (b) Germ-layer accuracy, wall time and peak memory; F1 score per germ layer. Each transferred cell-type label was converted to the germ layer most frequent for that cell type among the RNA cells and compared with the germ-layer annotation of the ATAC cell; all 9,977 ATAC cells were scored, and labels converted to "Unknown" were counted as errors. ‡ as in Fig. 4.

> **Fig. S7. Label transfer across libraries, sites and donors in bone-marrow mononuclear cells.** Accuracy of label transfer from RNA to ATAC in 70 scenarios (2,000 + 2,000 nuclei each; metadata with six categories), grouped by the relation between the RNA and the ATAC nuclei. Points, scenarios; black bars and numbers, arithmetic mean within the group. gPLS, guided-PLS; aggrPCA, Metadata-aggregated PCA with unit or least-squares (LS) projection; Guide only, the most frequent cell type of each metadata category. Scenarios share donors and sites and are not independent replicates.

### Response to Reviewers(該当箇所の差し替え)

`report/revision/RESPONSE_DRAFT.md` の 1.1、1.5、1.8 を今回の値に直してある(0.614 → 0.644、Pamona は全数の 0.679 を主にして 3,000 核の値を括弧書き、「約 1/10 の計算時間」を削除、CI による検定の記述をシナリオ数の記述に変更)。追加で入れる文:

> The label-transfer accuracy of guided-PLS on PBMC is now 0.644 instead of 0.616. The earlier value included the K-th returned component, whose singular value is numerically zero and whose direction depends on the solver; we now use only the components with non-zero singular values, which gives identical labels across solvers and numerical libraries.

> For the cross-donor analysis we no longer summarise the 70 scenarios by a single value. Fig. S7 shows the five groups separately, including those in which guided-PLS falls below the metadata-only predictor.

## 9. 査読対応メモ(実装の経緯、本文には入れない)

- 全成分の gPLS は、同じ 1.3.1・QR でも conda 環境(OpenBLAS 0.3.30)で 0.6161、コンテナ(OpenBLAS 0.3.32)で 0.6096 と値が動いた。有効成分ではどちらも 0.6439 でラベルが完全一致したので、図表はすべて有効成分に統一した。
- 旧 `_v1.3.1` パネル(gPLS 0.610、時間 49 秒)と `report/v1.3.1/figures/resource_values.csv` は全成分ジョブの値。図表の元データには使っていない。
- 2 成分の Organogenesis では、UMAP の距離(cosine)は 2 次元ベクトルの角度だけを見るので、gPLS の列は糸状の模様になる。代わりに標準化した 2 成分をそのまま散布図にした版 `FigS6_organogenesis_method_umap_gpls_as_scores` も置いた(他の 3 列は同じ)。どちらを使うかは未決定。
- ラベルの作り方についての事実(`src/preprocess_pbmc.R`): PBMC の cell type は RNA 側のクラスタリングとマーカー遺伝子スコアで付け、ATAC 側は同じ核のラベルをそのまま持つ。guide(coarse lineage、5 カテゴリ)はその cell type を対応表でまとめたもの。つまり PBMC では guide は評価ラベルの粗い版で、両モダリティで同じ核に同じ値が入る。「guide のみ」の 0.566 はこの構造から得られる水準を表す。Organogenesis の stage・germ layer・cell type は各データセットに付属するメタデータの列(`DATA_CONTEXT.md`)。どの手法に有利・不利かの判断はここではしていない。
- 古い記述の訂正: `report/revision/RESULTS.md`、`report/revision/RESPONSE_DRAFT.md`、`docs/revision_summary.md`、`plot/Figures/paper_takeaway.md`、`plot/Figures/figure_index.md`、`CLAUDE.md`。旧値は実行条件を添えて残し、「[2026-12-22: …]」で現在の値を併記した。
- 旧 Fig. S7(Bulk)は別リポジトリで S8 になる(本リポジトリでは変更なし)。
