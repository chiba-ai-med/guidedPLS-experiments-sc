# シングルセルの Fig. 4・S6・S7 最終版(BIOINF-2026-2613 改訂)

作成日: 2026-12-22。開始時点の commit: `9ff41154e022dbeb4a38a7cff8c5e81538fe6ddc`(`main` = `origin/main`)。
このファイルの成果物は commit していない。[その後 commit `99925f5` として push 済み。下の 2026-12-22 追記分は未 commit。]

**2026-12-22 追記(commit `99925f5` の後)**: Fig. S6 の胚葉採点を、固定した対応表で採点し直した(§2 の Fig. S6、§3、§8、§10)。
Fig. 4(PBMC)と Fig. S7(BMMC)の数値と図は変えていない(表は commit `99925f5` とバイト一致)。旧い S6 の値は「旧採点」として残してある。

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
| (参考・不採用)guided-PLS 全 5 成分 | 0.6095(改訂解析のシナリオ `PBMC_paired`/g5、コンテナ)/ 0.6096(通常解析の入力、コンテナ)/ 0.6161(通常解析の入力、conda 環境)|

3,000 核サブセットの旧 Pamona 比較(Pamona 0.767、gPLS 0.629、Seurat 0.835)は別表 `pbmc_pamona_subset_3000.csv` に分けてある。

PBMC の予測に依存する補足図(`plot/Figures/supplementary/PBMC/`、新規ファイル):
`FigS3_pbmc_alluvial_{gpls,pamona}`、`FigS4_pbmc_confusion_{gpls,pamona}`、`FigS5_pbmc_per_class_f1_heatmap`(5 手法 × 11 cell types)。
いずれも Fig. 4b と同じ予測ラベルから描いている。Seurat / Harmony / Scanorama の S3・S4 は予測が変わらないので既存の ZIP のものがそのまま使える。
既存 ZIP 内の gPLS の図は全 5 成分(v1.2.0)の旧版。

### Fig. S6(Organogenesis)— `plot/Figures/supplementary/Organogenesis/`

`FigS6_organogenesis_method_umap`、`_method_accuracy`、`_method_time`、`_method_memory`、`_per_class_f1_heatmap`、
`_method_legend`、`_umap_legend_{modality,stage,germlayer}`、`_composite`。

guide = stage(3 カテゴリ)、評価 = germ layer。予測された cell type を固定した対応表で胚葉に置き換え、ATAC の配布メタデータの `Germ.layer` と比べる。
分母は ATAC 全 9,977 細胞、除外 0。対応表で未確定の型を予測された細胞は "Unknown" として誤りに数える(全手法に同じ規則)。
予測と埋め込みは 4 手法とも既存のもの(ハッシュ不変)。時間とメモリは測り直していない。

| 手法 | Germ-layer accuracy | 正解数 / 分母 | "Unknown" と予測された数 | (旧採点)精度・正解数・Unknown | 時間 | メモリ |
|---|---|---|---|---|---|---|
| gPLS(2 成分) | **0.4168** | 4,158 / 9,977 | 225 | 0.2668・2,662・4,139 | 34.2 秒 | 2.19 GB |
| Seurat | 0.8621 | 8,601 / 9,977 | 202 | 0.4818・4,807・4,685 | 89.3 秒 ‡ | 8.25 GB ‡ |
| Harmony | 0.7292 | 7,275 / 9,977 | 0 | 0.2258・2,253・7,238 | 59.1 秒 ‡ | 7.43 GB ‡ |
| Scanorama | 0.7037 | 7,021 / 9,977 | 2 | 0.2959・2,952・6,867 | 87.4 秒 ‡ | 6.45 GB ‡ |

胚葉別 F1(gPLS / Seurat / Harmony / Scanorama。正解の細胞数): Mesoderm 0.561 / 0.902 / 0.805 / 0.751(6,487)、Neuroectoderm 0.231 / 0.848 / 0.782 / 0.765(2,980)、
Surface ectoderm 0.040 / 0.751 / 0.261 / 0.298(322)、ExE embryo 0.000 / 0.447 / 0.624 / 0.482(120)、Endoderm 0.000 / 0.367 / 0.035 / 0.103(68)。
混同行列("Unknown" 列つき、新旧)は `figS6_organogenesis_confusion.csv`。

- **gPLS は 4 手法中で最も低く、stage ごとの RNA の最頻胚葉を割り当てた場合の 0.650 も下回る。** この 0.650 は、RNA の各細胞を改訂対応表で胚葉に直し、stage ごとに最頻値をとったもの(E8.5 / E9.5 / E10.5 とも Mesoderm、1,377 / 1,022 / 2,485 細胞)を同じ stage の ATAC 細胞に割り当てた値(6,487 / 9,977、`figS6_stage_majority_baseline.csv`)。ATAC の正解は採点にだけ使う。「ATAC の正解で最大のクラスを返す」診断(同じ 0.650)や、「stage ごとの最頻 cell type を後から変換する」規則とは導出が別。なお 0.267 → 0.417 は同じ 2 成分の予測を旧表・新表で採点した比較で、初稿の 0.271(3 成分、旧表)とは別の値。 旧採点では Harmony・Scanorama の予測の約 7 割が対応表にない型で誤り扱いになっており、順位が入れ替わって見えていた。
- 補助診断(図には不使用): 対応表で胚葉が決まった予測だけを分母にした精度は gPLS 0.4264(9,752)、Seurat 0.8799(9,775)、Harmony 0.7292(9,977)、Scanorama 0.7039(9,975)。
- 評価できない正解クラスはない(5 つの胚葉すべてに RNA 側の型が対応する)。

**対応表**: `config/organogenesis_celltype_germ_layer.tsv`(版 1、67 型。sha256 は `config/organogenesis_celltype_germ_layer.version.json`)。

- 旧: RNA 側の `germ_layer` は配布メタデータの列ではなく、`src/merge_rna.R` に書かれた辞書から作った列だった(RNA の `cell_annotate.csv.gz` に胚葉の列はない)。辞書は 60 キーあるがデータにある名前は 28 型(4,798 細胞)だけで、残り 39 型(5,202 細胞)は "Unknown"、ExE embryo に対応する型はなかった。完全一致・文字列で引いており、factor の番号で引く誤りは起きていない(辞書を名前で引き直して既存の列と一致)。原因は辞書の不足(データにない名称で書かれていた)で、注釈の欠損や表記ゆれではない。
- 新: RNA atlas の著者(Qiu et al. 2022)が解析コードと一緒に公開している型の群分け(`ChengxiangQiu/tome_code`、`help_code/mouse_celltype_group.txt`。群の定義は同 `create_map.py`: neuroectoderm / surface ectoderm / endoderm / mesoderm / exe / other)を、採点の前に表として固定した。予測、ATAC の正解の頻度、両者の一致度は使っていない。部分一致による代入もしていない。
- 規則: 群が "other" の型、および同じ型名が ATAC の配布メタデータで別の胚葉に入っている型は未確定("Unknown")。ATAC 側はこの名称体系の照合だけに使った(共通する 39 名のうち 38 名で一致)。
- 結果: 65 型・9,693 細胞が確定(Mesoderm 29 型 4,884、Neuroectoderm 24 型 4,022、Surface ectoderm 7 型 613、Endoderm 4 型 150、ExE embryo 1 型 24)。未確定は 2 型・307 細胞:
  - Neuromesodermal progenitors(306 細胞): 著者の表は neuroectoderm、ATAC の体系は Mesoderm で食い違う。二系統にまたがる前駆細胞。
  - Primordial germ cells(1 細胞): 著者の表で "other"(どの胚葉にも入らない)。
- 診断(図には不使用、`figS6_diagnostics_not_used.csv`): Neuromesodermal progenitors を Neuroectoderm にすると gPLS 0.4340 / Seurat 0.8652、Mesoderm にすると gPLS 0.4220。Harmony・Scanorama は変わらない。順位は変わらない。
- 行の対応の検証: 予測ファイルに細胞 ID の列はない。gPLS・Harmony・Scanorama は、ID つきの埋め込みから予測を作り直して保存ファイルと全 9,977 行一致(行を入れ替えると一致率 0.05〜0.09)。**Seurat は完全には再現していない**(TransferData の出力で、保存した埋め込みの kNN とは別物)。生成コードが query オブジェクトの行順で書くこと、`.rds` の細胞順がメタデータと同じこと、埋め込み kNN との一致率 0.631(入れ替えると 0.040)までを確認した。
- 図の変更: 胚葉の精度、F1、UMAP の胚葉の行、胚葉の凡例、合成図だけ描き直した。UMAP の座標は同じ設定で作り直してキャッシュした(`output/final_v131/Organogenesis/figS6_umap_coords.csv`)。modality と stage の行は旧 PNG と全画素一致、胚葉の行は点の位置が同じで色だけが違う。時間・メモリのパネル、手法・modality・stage の凡例は書き換えていない。
- この表を参照する他の図: なし(Fig. 4、S3〜S5、S7 は使わない)。`src/merge_rna.R` は今後この表を読むようにしたが、前処理は再実行していない。guide に RNA 側の胚葉を使う条件(`germlayer`、`stage_germlayer`)の既存出力は旧辞書のままで、論文の図には使っていない。再生成すれば値が変わる。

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
| Organogenesis gPLS germ-layer 精度 | 0.271(v1.2.0、全 3 成分)/ 0.280(1.3.1、全 3 成分)/ 0.267(2 成分、旧採点) | 0.417 | 3 成分中 2(0.280 → 0.267)。そのうえで胚葉の対応表を固定版に替えた(0.267 → 0.417)。予測は同じ |
| Organogenesis 比較手法の germ-layer 精度 | Seurat 0.482、Harmony 0.226、Scanorama 0.296(旧採点) | 0.862、0.729、0.704 | 対応表だけの違い。予測は同じ |
| Organogenesis gPLS 時間 / メモリ | 137 秒 / 5.22 GB(v1.2.0) | 34.2 秒 / 2.19 GB | 同上 |
| BMMC gPLS | 70 件の中央値 0.515(全成分) | 条件別平均 0.649 / 0.650 / 0.478 / 0.479 / 0.397 | 条件を混ぜた 1 つの値では別ライブラリでの低下が見えない |
| Pamona(PBMC) | 0.767(3,000 核サブセット) | 0.679(全 10,000 核) | 全数で実行した。図は全数の値 |
| guide のみの水準 | 「約 0.30」(`paper_takeaway.md` の推定) | 0.566(実測) | 推定が誤っていた |
| aggrPCA の計算時間 | 「gPLS の約 1/13」(v1.2.0 の SVD との比較) | BMMC で両者とも約 2 秒 | QR ソルバーで gPLS が速くなり、差がなくなった |

使ってはいけない値: 旧採点の 0.2668 / 0.4818 / 0.2258 / 0.2959(対応表が不完全)、0.2801(Organogenesis 全 3 成分の germ-layer 精度、旧採点)、0.0278(2 成分の **cell type** 精度。germ-layer 精度ではない)、stage+germlayer guide の値、5 成分や 3,000 核サブセットの CI。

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
python3 src/final_tables.py                          # report/final_v131/tables/*.csv(pbmc / s6 / s7 を個別指定も可)
python3 tests/check_final_results.py                 # 独立な検算 -> report/final_v131/verification.csv
Rscript src/final_figures.R all                      # 図(fig4 / fig4_legend / pbmc_supp / figS6 / figS6_scoring / figS7 を個別指定も可)
```

前提: 既存の `output/{PBMC,Organogenesis}/`(前処理、比較手法)、`output/pamona_full/`、`report/v1.3.1/revision/tables/`、`report/revision/pamona_full/`。
Snakemake のルールには組み込んでいない(直接実行)。

## 7. テストと検算

- `tests/test_final_rank.R`: 全項目合格。選択規則(特異値 0 が 2 つある場合、境界値を含む)、先頭特異値 0・非有限値・並び順の異常でエラー、行 ID の入れ替え・長さ違い・重複の検出、既知解の一致、**特異値 0 の列だけを変えても使用列・近傍・予測が変わらない**こと、全列を使う版では近傍が変わる(=取り違えを検出できる)こと、参照行を入れ替えると予測が変わること、定数列でエラー。
- `tests/test_org_germ_layer.py`(51 項目。§11 の修正前は 30)、`tests/test_org_germ_layer.R`: 対応表と採点の小さい既知解と、誤った実装なら落ちる対照(§10)。
- `tests/check_final_results.py`: **94 項目合格、不合格 0**(§11 の修正後。`368278f` の時点では 89)。以下は当時の記述: 89 項目(2026-12-22 の S6 採点・PBMC 補正別の項目を追加後。下の「主な内容」は 1 回目の時点の記述で、Organogenesis の項は §10 に置き換わる)。1 回目は 54 項目(`report/final_v131/verification.csv`)。R と独立に numpy の総当たり kNN で予測を作り直して照合。主な内容:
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

> **Computational cost.** Wall time and peak memory of guided-PLS cover the job from reading the prepared matrices to writing the output (fitting, selecting components and label transfer included) on one thread, as the median of three runs. For Seurat, Harmony and Scanorama they are single earlier measurements of the job from reading the preprocessed objects to writing the output, and for Pamona they cover the embedding step only (principal component analysis and label transfer not included; one run, executed at the same time as another Pamona run). The measured intervals differ, and the values are not a ranking of speed.

> **Germ layer of the organogenesis cell types.** The ATAC data are distributed with a germ-layer annotation (mesoderm, neuroectoderm, surface ectoderm, endoderm, extra-embryonic). The RNA atlas is not; we assigned each of its 67 cell types to a germ layer with the cell-type grouping provided by the authors of the atlas with their analysis code. Two cell types were left unassigned: neuromesodermal progenitors, for which that grouping and the ATAC annotation disagree, and primordial germ cells, which the grouping places in no germ layer. The table was fixed before scoring and is provided with the code.

### Results

> On the PBMC data, guided-PLS with the coarse lineage metadata (five categories, four components) transferred the 11 cell-type labels from RNA to ATAC with an accuracy of 0.644 (95% CI 0.635–0.653), compared with 0.867 for Seurat, 0.317 for Harmony, 0.476 for Scanorama and 0.679 for Pamona given the same metadata as a prior (Fig. 4). A predictor that uses the metadata alone, assigning the most frequent cell type of each category, reached 0.566, and Metadata-aggregated PCA reached 0.611 (unit projection) and 0.633 (least-squares projection). The guided-PLS job, from reading the prepared matrices to the written output, took 47 s and 2.8 GB; the embedding step of Pamona alone took 1,595 s and 19.8 GB (different measured intervals; Fig. 4b).

> On the organogenesis data, with developmental stage as the metadata (three categories, two components), germ-layer accuracy was 0.417 for guided-PLS, 0.862 for Seurat, 0.729 for Harmony and 0.704 for Scanorama (Fig. S6); guided-PLS was the least accurate method on this data set. The most frequent germ layer among RNA cells was mesoderm at each of the three developmental stages. Assigning the corresponding stage-wise majority label to ATAC cells yielded an accuracy of 0.650, compared with 0.417 for guided-PLS.

> On the bone-marrow data, guided-PLS reached a mean accuracy of 0.65 when RNA and ATAC came from the same library (same nuclei, or different nuclei of the same donor and site), above the metadata-only predictor (0.62). When they came from different libraries, its accuracy decreased to 0.48 (same donor at another site), 0.48 (another donor at the same site) and 0.40 (another donor at another site), below the metadata-only predictor (0.56, 0.56 and 0.49). Metadata-aggregated PCA with the least-squares projection stayed at or above the metadata-only predictor in all five groups (0.67, 0.67, 0.58, 0.58 and 0.52), and Seurat was the most accurate throughout (0.76, 0.76, 0.67, 0.61 and 0.55) (Fig. S7).

### Captions

> **Fig. 4. Integration of single-cell RNA and ATAC profiles of PBMCs.** (a) UMAP of the embeddings of guided-PLS (gPLS; four components), Seurat, Harmony, Scanorama and Pamona (metadata as prior) for 10,000 RNA and 10,000 ATAC profiles, coloured by modality (top), by coarse-grained cell type, which is the metadata given to gPLS and Pamona (middle), and by cell type (bottom). (b) Label transfer accuracy from RNA to ATAC for the 11 cell types, wall time and peak memory. Labels were transferred with `TransferData` for Seurat and with k-nearest neighbours (k = 11) in the embedding for the other methods. Time and memory: gPLS, whole job, median of three runs; ‡ whole job, a single earlier run; † embedding step only (principal component analysis and label transfer not included).

> **Fig. S6. Integration of single-cell RNA and ATAC profiles of mouse organogenesis.** (a) UMAP of the embeddings of gPLS (metadata: developmental stage; two components), Seurat, Harmony and Scanorama for 10,000 RNA and 9,977 ATAC cells, coloured by modality, stage and germ layer. (b) Germ-layer accuracy, wall time and peak memory. Each transferred cell-type label was converted to a germ layer with the cell-type grouping of the RNA atlas and compared with the germ-layer annotation distributed with the ATAC data; all 9,977 ATAC cells were scored, and the two cell types without an assigned germ layer (neuromesodermal progenitors, primordial germ cells) were counted as errors when predicted. Time and memory: gPLS, from reading the prepared matrices to the written output, median of three runs; ‡ from reading the preprocessed objects to the written output, a single earlier run.

> **Fig. S7. Label transfer across libraries, sites and donors in bone-marrow mononuclear cells.** Accuracy of label transfer from RNA to ATAC in 70 scenarios (2,000 + 2,000 nuclei each; metadata with six categories), grouped by the relation between the RNA and the ATAC nuclei. Points, scenarios; black bars and numbers, arithmetic mean within the group. gPLS, guided-PLS; aggrPCA, Metadata-aggregated PCA with unit or least-squares (LS) projection; Guide only, the most frequent cell type of each metadata category. Scenarios share donors and sites and are not independent replicates.

### Response to Reviewers(該当箇所の差し替え)

[2026-12-22 更新: Part 1 の 1.1、1.4〜1.8 を書き直し、1.9(Fig. S6 の採点の訂正)を追加した。変更点の一覧は同ファイル Part 2 の 0 節。以下は 1 回目の改訂時の記述。] `report/revision/RESPONSE_DRAFT.md` の 1.1、1.5、1.8 を今回の値に直してある(0.614 → 0.644、Pamona は全数の 0.679 を主にして 3,000 核の値を括弧書き、「約 1/10 の計算時間」を削除、CI による検定の記述をシナリオ数の記述に変更)。追加で入れる文:

> The label-transfer accuracy of guided-PLS on PBMC is now 0.644 instead of 0.616. The earlier value included the K-th returned component, whose singular value is numerically zero and whose direction depends on the solver; we now use only the components with non-zero singular values, which gives identical labels across solvers and numerical libraries.

> For the cross-donor analysis we no longer summarise the 70 scenarios by a single value. Fig. S7 shows the five groups separately, including those in which guided-PLS falls below the metadata-only predictor.

## 9. 査読対応メモ(実装の経緯、本文には入れない)

- 全成分の gPLS は、同じ 1.3.1・QR・同じ入力(通常解析)でも conda 環境(OpenBLAS 0.3.30)で 0.6161、コンテナ(OpenBLAS 0.3.32)で 0.6096 と値が動いた。0.6095 は別の実行(改訂解析のシナリオ `PBMC_paired`/g5 をコンテナで実行、`report/v1.3.1/revision/tables/all_metrics.csv`)の値で、0.6096 とは出どころが違う(`report/v1.3.1/summary.md`)。「一致」と書いてよいのは有効成分のラベルを照合した conda 環境とコンテナの組だけ。有効成分ではどちらも 0.6439 でラベルが完全一致したので、図表はすべて有効成分に統一した。
- 旧 `_v1.3.1` パネル(gPLS 0.610、時間 49 秒)と `report/v1.3.1/figures/resource_values.csv` は全成分ジョブの値。図表の元データには使っていない。
- 2 成分の Organogenesis では、UMAP の距離(cosine)は 2 次元ベクトルの角度だけを見るので、gPLS の列は糸状の模様になる。代わりに標準化した 2 成分をそのまま散布図にした版 `FigS6_organogenesis_method_umap_gpls_as_scores` も置いた(他の 3 列は同じ)。どちらを使うかは未決定。
- ラベルの作り方についての事実(`src/preprocess_pbmc.R`): PBMC の cell type は RNA 側のクラスタリングとマーカー遺伝子スコアで付け、ATAC 側は同じ核のラベルをそのまま持つ。guide(coarse lineage、5 カテゴリ)はその cell type を対応表でまとめたもの。つまり PBMC では guide は評価ラベルの粗い版で、両モダリティで同じ核に同じ値が入る。「guide のみ」の 0.566 はこの構造から得られる水準を表す。Organogenesis の stage と cell type は各データセットに付属するメタデータの列。germ layer は ATAC 側だけが配布メタデータの列(`Germ.layer`)で、RNA 側は cell type から対応表で作る(§2 の Fig. S6。[2026-12-22 訂正: 以前は「どちらも付属の列」と書いていた])。どの手法に有利・不利かの判断はここではしていない。
- 古い記述の訂正: `report/revision/RESULTS.md`、`report/revision/RESPONSE_DRAFT.md`、`docs/revision_summary.md`、`plot/Figures/paper_takeaway.md`、`plot/Figures/figure_index.md`、`CLAUDE.md`。旧値は実行条件を添えて残し、「[2026-12-22: …]」で現在の値を併記した。
- 旧 Fig. S7(Bulk)は別リポジトリで S8 になる(本リポジトリでは変更なし)。

## 10. 2026-12-22 追記: Fig. S6 の再採点と PBMC の補助解析(commit `99925f5` の後)

### 追加・変更したファイル

| ファイル | 内容 |
|---|---|
| `config/organogenesis_celltype_germ_layer.tsv`、`.version.json` | 固定した対応表(67 型)と版・ハッシュ。旧採点の対応は `report/final_v131/tables/figS6_old_mapping/figS6_celltype_to_germ_layer_map.csv`(型名キー)で定義し、メタデータの `germ_layer` 列は使わない |
| `src/org_build_germ_layer_table.py` | 著者の群分けファイル(ダウンロードしたもの。リポジトリには入れない)から対応表を作る |
| `src/org_germ_layer.py`、`src/org_germ_layer.R` | 表の読み込み・検査・適用、ID 結合、採点(Python と R で同じ表を読む) |
| `src/org_rescore_germ_layer.py`、`src/org_rds_cell_order.R` | 行順の確認、旧採点の再現、新採点。`--publish` で `report/final_v131/tables/` に反映 |
| `src/pbmc_reference_tables.py` | PBMC のクラスサイズ補正を有効成分で採点し直し、回答書用の参照表を作る |
| `src/cost_scope_table.py` | 時間・メモリの各値が何を測ったものかの表 |
| `src/final_tables.py`、`src/final_figures.R`、`src/merge_rna.R`、`tests/check_final_results.py` | 対象を選べるようにし、S6 は共通の表を参照 |
| `report/final_v131/tables/figS6_*.csv` | 新採点(旧版は `figS6_old_mapping/`)。追加: `figS6_organogenesis_confusion.csv`、`figS6_rna_mapping_summary.csv`、`figS6_prediction_row_order_checks.csv`、`figS6_rescore_checks.csv`、`figS6_diagnostics_not_used.csv` |
| `report/final_v131/tables/pbmc_class_size_variants_valid_components.csv`、`pbmc_values_for_response.csv`、`cost_measurement_scope.csv` | PBMC の補助解析と測定範囲 |
| 図 | `FigS6_organogenesis_{method_umap,method_umap_gpls_as_scores,method_accuracy,per_class_f1_heatmap,umap_legend_germlayer,composite}`、`Fig4_method_legend`(注記の文言のみ) |

### 再現コマンド

```bash
python3 tests/test_org_germ_layer.py && Rscript tests/test_org_germ_layer.R
python3 src/org_build_germ_layer_table.py <ダウンロードした mouse_celltype_group.txt>   # 表を作り直す場合のみ(ハッシュを照合する)
Rscript src/org_rds_cell_order.R                     # .rds の細胞順(重い読み込み。他のジョブがないときに)
python3 src/org_rescore_germ_layer.py --publish      # = python3 src/final_tables.py s6
python3 src/pbmc_reference_tables.py && python3 src/cost_scope_table.py
python3 tests/check_final_results.py
Rscript src/final_figures.R figS6_scoring            # 採点に依存する S6 のパネルだけ
Rscript src/final_figures.R fig4_legend              # Fig. 4 の手法凡例だけ
```

### PBMC の補助解析(有効成分、5 カテゴリ guide、10,000 核、k = 11)

| 集約 | RNA→ATAC | ATAC→RNA | balanced accuracy(RNA→ATAC) | macro-F1(RNA→ATAC) | FOSCTTM |
|---|---|---|---|---|---|
| 標準(クラス和、guidedPLS 1.3.1) | 0.6439 | 0.5913 | 0.507 | 0.508 | 0.172 |
| クラス平均(和 / n) | 0.4375 | 0.6232 | 0.599 | 0.536 | 0.139 |
| 和 / √n | 0.6599 | 0.6512 | 0.625 | 0.604 | 0.123 |

- 補正 2 種は `src/rev_linear_methods.R` 内の再実装で、2026-12-08 に保存したスコア(5 列)の先頭 4 列を採点し直したもの。**1.3.1 で再 fit はしていない**。`all_metrics.csv` に残る値(0.4222、0.6022 など)は 5 列の結果なので使わない。
- この 1 データでは √n 補正が標準より両方向で高かった。既定は変えていない。事後に選んだ変法として主結果にはしない。
- 粒度(gPLS 有効成分 / guide のみ、RNA→ATAC): 2 カテゴリ 0.3603 / 0.4341、3 カテゴリ 0.4750 / 0.5180、5 カテゴリ 0.6439 / 0.5660、7 カテゴリ 0.8319 / 0.7226。11 型・17 クラスタは guide のみが 1.0(構成上)なので別扱い(gPLS 0.9237、0.9551)。FOSCTTM は 0.237 / 0.206 / 0.172 / 0.075 / 0.054 / 0.068 で単調ではない。
- 逆方向(ATAC→RNA、5 カテゴリ): gPLS 0.5913、aggrPCA(unit)0.6560、aggrPCA(LS)0.6389、guide のみ 0.5660。

### 時間・メモリの測定範囲(`cost_measurement_scope.csv`)

- gPLS: 用意済みの行列(`.mtx`)の読み込みから出力まで、1 スレッド、3 回の中央値(PBMC 47.42 秒、Organogenesis 34.18 秒)。
- Seurat・Harmony・Scanorama(‡): 前処理済みの `.rds` の読み込みから出力まで、2026-06-01 の 1 回(Snakemake `benchmark:`)。スレッド数は rule で 4 を宣言、スクリプト側では制限していない。同時実行の有無は記録がない。
- Pamona(†): 埋め込みのみ(PCA と label transfer を含まない)、1 回、prior なしの実行と同時。スレッド数は制限しておらず記録もない。
- 測定範囲が違うので、速度の順位や倍率は書かない。図の注記(S6 の合成図、`Fig4_method_legend`)にも範囲を書いた。**`Fig4_pbmc_composite` の注記は描き直していない**(「whole job」のまま。描き直すと 5 手法の UMAP を再計算することになるため。論文の図注は §8 の Fig. 4 の文言に、‡ の範囲を S6 と同じ書き方で入れること)。S6 の再採点では時間を更新していない。
- QR ソルバーの fit 関数だけの測定(32.836 → 1.213 秒など)は別の表の値で、図の時間とは別。

### 実行していないこと

- 前処理、4 手法の fit、Pamona、時間・メモリ測定の再実行(依頼どおり不要)。
- Seurat の予測ファイルの行順の完全な再現(TransferData の再実行が必要)。
- クラスサイズ補正の 1.3.1 での再 fit(再実装のためパッケージ版とは無関係)。balanced accuracy 以外の区間は `pbmc_class_size_variants_valid_components.csv` にある(bootstrap、固定した予測に対する区間)。

## 11. 2026-12-22 追記(2): 旧採点の定義と原稿用メモの修正(commit `368278f` の後、未 commit)

- **前処理の新旧に依存しないようにした。** 旧採点は保管済みの表(型名キー)から、新採点は固定した TSV から読む。`rna_metadata.csv` の `germ_layer` 列(現在のキャッシュでは旧辞書、前処理をやり直すと新辞書)は採点・件数・表の再構築のどこにも使わない(`src/org_germ_layer.py` の `load_old_map` / `maps_for` / `score_old_new`、`src/org_rescore_germ_layer.py`、`src/org_build_germ_layer_table.py`、`tests/check_final_results.py`)。`src/build_org_fig4.R` は旧図用の旧スクリプトで、この列を使ったまま(現行の図表では使っていない)。
- 検算: 実データで `germ_layer` 列を新辞書に書き換えた一時コピーに対して再採点し、出力 7 表が現行とバイト一致。表の再構築も確定版とバイト一致。数値は commit `368278f` から不変(旧 28 型・4,798 細胞、新 65 型・9,693 細胞、未確定 2 型・307 細胞。正解数 旧 2,662 / 4,807 / 2,253 / 2,952、新 4,158 / 8,601 / 7,275 / 7,021。F1 と混同行列の表もバイト一致)。
- stage ごとの RNA の最頻胚葉(§2)を追加。図は追加していない。
- 図: `FigS6_organogenesis_umap_legend_stage` と合成図の stage の凡例を E8.5 → E9.5 → E10.5 の順にした(色は時点の名前に固定で以前と同じ)。UMAP の 2 ファイル(別案を含む)、精度、F1、他の凡例は全画素一致。合成図で変わったのは凡例の部分だけ。座標は保存済みのものを使用。
- 図の構成: 合成図の b は精度・時間・メモリの 3 図。胚葉別 F1(`FigS6_organogenesis_per_class_f1_heatmap`)は合成図に入っていない別ファイル。§8 の図注案から F1 を外した。F1 を論文に載せる場合は別パネルとして図注に足す。
- Seurat の予測は ID の列がなく、行順は間接確認のまま(§2)。
- 再現: `python3 tests/test_org_germ_layer.py`、`python3 src/final_tables.py s6`、`python3 tests/check_final_results.py`、`Rscript src/final_figures.R figS6_scoring figS6_stage_legend`。別のキャッシュ状態の確認は `ORG_RNA_META=<一時コピー> ORG_RESCORE_OUT=<一時出力先> python3 src/org_rescore_germ_layer.py`。

## 12. Fig. S6a の描き方の比較 (2026-12-24。§13 で決着: gPLS 列は標準化した 2 成分の直接表示を採用)

gPLS は有効 2 成分なので、cosine UMAP では糸状になる。距離を Euclidean に変えた UMAP (4 手法とも) と、UMAP を使わず 2 成分をそのまま描いた図を比較用に作成した。現行図・座標・集計表は変更していない。図は `plot/Figures/supplementary/Organogenesis/euclidean_trial/`、記録と判断待ちの点は `report/final_v131/figS6_euclidean_trial/README.md`、コードは `src/figS6_euclidean.R`。

## 13. 2026-12-24 追記: Fig. S6 に Pamona(発生ステージを prior)を追加、gPLS 列は直接表示に確定

**この節の結果は `paper-r1`(commit `0bdcf01`、Zenodo 10.5281/zenodo.25587058)の収録範囲外。** タグ・Release・DOI は変更していない。§2 の Fig. S6 の記述(4 手法、gPLS は UMAP)はその時点の版で、現行はこの節。

### 採用する図と数値(分母はすべて ATAC 9,977 細胞)

| 手法 | 正解数 | 精度 | 予測 Unknown | 時間 | メモリ | 測定範囲 |
|---|---:|---:|---:|---:|---:|---|
| gPLS(stage、有効 2 成分) | 4,158 | 0.417 | 225 | 34.2 秒 | 2.19 GB | 用意済みの行列の読み込みから出力まで、1 スレッド、3 回の中央値 |
| Seurat | 8,601 | 0.862 | 202 | 89.3 秒 ‡ | 8.25 GB ‡ | 前処理済みオブジェクトから出力まで、6/1 の 1 回 |
| Harmony | 7,275 | 0.729 | 0 | 59.1 秒 ‡ | 7.43 GB ‡ | 同上 |
| Scanorama | 7,021 | 0.704 | 2 | 87.4 秒 ‡ | 6.45 GB ‡ | 同上 |
| **Pamona(stage を prior、全細胞)** | **4,398** | **0.441** | **578** | 1,146 秒 † | 19.69 GB † | 埋め込み工程のみ(30 PC の読み込み → Pamona → 埋め込みの保存)、4 スレッド、1 回 |
| (参照)stage ごとの RNA の最頻胚葉 | 6,487 | 0.650 | 0 | — | — | 図の列には入れない |

- Pamona は gPLS より 240 細胞(+0.024)多く正解するが、stage の最頻胚葉(0.650)を 2,089 細胞(−0.209)下回る。gPLS は 5 手法中で最も低いまま(0.650 との差 −0.233)。メタデータを使わない 3 手法(Seurat、Harmony、Scanorama)はいずれも 0.70 以上。
- 0.024 の差に信頼区間や検定は付けていない。「Pamona が gPLS より良い」とは書かず、数値を並べるにとどめる。
- 胚葉別 F1(Pamona): Mesoderm 0.561、Neuroectoderm 0.392、Surface ectoderm 0.033、Endoderm 0.000、ExE embryo 0.000。
- 速度の順位は主張しない(測定範囲が違う)。Pamona の測定中、他の計算ジョブはなかったが、ファイル編集とパッケージキャッシュの削除(約 1 分、ディスクのみ)が同時にあった。

### 図(`plot/Figures/supplementary/Organogenesis/`、PDF と 300 dpi PNG)

`FigS6_organogenesis_composite`(正式版。a = 3 行 × 5 列、b = 精度・時間・メモリ)、`_composite_preview`(軽い PNG)、`_method_umap_gpls_as_scores`(a のみ)、`_method_{accuracy,time,memory}`、`_per_class_f1_heatmap`(5 手法、単独ファイル)、`_method_legend`。

- S6a の左列(gPLS)は UMAP ではなく、有効 2 成分をモダリティ別に `scale()` で標準化した散布図(kNN の入力そのもの)。右 4 列は cosine UMAP。合成図では手法名の下に “Scores 1 and 2 (standardised within modality)” / “UMAP 1 and 2” と表示。
- Seurat・Harmony・Scanorama の座標は既存の `figS6_umap_coords.csv`(ハッシュ不変)を cell ID で照合して使用。Pamona だけ 30 次元から cosine UMAP を 1 回計算し(n_neighbors 30、min_dist 0.3、seed 42、4 スレッド)、`figS6_umap_coords_pamona.csv` に保存。
- `figS6`、`figS6_scoring`、`figS6_stage_legend` のどのターゲットでも同じ 5 列・直接表示になる。
- 旧 4 手法版: `FigS6_organogenesis_method_umap`(gPLS も UMAP)は描き直さず残してある。旧い合成図などは `git show 0bdcf01:<path>` で取り出せる。`euclidean_trial/` は変更していない(`src/figS6_euclidean.R` の `plot` は 4 手法の表を前提にしているので、再実行するなら `0bdcf01` の表で)。

### Pamona の入力と設定

- 入力は gPLS と同じ `output/Organogenesis/guidedpls_input/stage/X1.mtx`(細胞 × RNA HVG 3,000)と `X2.mtx`(細胞 × TF-IDF ATAC peak 63,624)。疎のまま `.rds` にしただけで、GAM は使わない。
- 細胞順は、入力メタデータ・前処理メタデータ・Y1/Y2・前処理オブジェクトの細胞順の 4 つが一致することを確認(行数だけでは決めていない)。Stage 別の RNA / ATAC は E8.5 3,003 / 2,902、E9.5 2,063 / 2,685、E10.5 4,934 / 4,390。
- フィットに渡すメタデータは `cell_id` と `guide_stage` だけ。細胞型・胚葉・正解は PCA・prior・埋め込みに入らない。直接のペアは仮定しない。
- Fig. 4 の全数 Pamona と同じ実装: モダリティ別の標準化済み上位 30 PC(seed 42)、Pamona 0.1.0、n_neighbors 10、epsilon 0.001、Lambda 1.0、output_dim 30、prior は RNA 行 × ATAC 列で同一ステージ 0.5・他 1.0、seed 42(Pamona 内部 seed 666)。上限は今回の呼び出しだけ 10,000(`config/config.yaml` の 3,000 は不変)。サブサンプルなし。prior なしの実行はしていない。
- 予測: Pamona の 30 次元を再標準化せず、RNA → ATAC の Euclidean 11 近傍で RNA の細胞型を多数決(同票は辞書順先頭)、そのあと固定辞書で胚葉に変換。予測 Unknown は誤り。埋め込みと予測に `cell_id` を保存。

### 再現コマンド

```bash
export PATH=/home/koki/anaconda3/envs/r-guidedpls/bin:$PATH
python3 tests/test_org_pamona.py            # 小規模テスト(実データ不要)
bash workflow/figS6_pamona.sh               # 準備 → PCA → Pamona(約 20 分、約 20 GB)→ 埋め込みと予測。完了済みの工程は再利用
python3 src/final_tables.py s6              # 5 手法の採点と表(既存 4 手法は保存済みの予測を再集計)
python3 src/cost_scope_table.py
Rscript src/final_figures.R figS6           # 図(Pamona の UMAP は初回だけ計算)
python3 tests/check_final_results.py        # 112 項目
```

出力: `output/final_v131/Organogenesis/pamona_stage/`(Git 管理外。`scenario/`、`pca/`、`fit/`、`logs/`、`embeddings.csv`、`predicted_labels.csv`、`cost.json`)、表は `report/final_v131/tables/figS6_*.csv` と `cost_measurement_scope.csv`。

### テスト

`tests/test_org_pamona.py` 11、`tests/test_org_germ_layer.py` 51、`tests/check_final_results.py` 112(既存 4 手法の正解数・Unknown の固定値、Stage majority 6,487、Pamona の独立再集計、描画座標の照合を含む)、`tests/test_org_germ_layer.R`、`tests/test_final_rank.R`: すべて合格。既存 4 手法の表の行、既存の埋め込み・予測・座標キャッシュ、Fig. 4・S3〜S5・S7 のファイルは変更なし(ハッシュで確認)。

### 実行していないこと

既存 4 手法の再学習・再予測・UMAP 再計算・時間の再測定、prior なしの Pamona、複数 seed、Pamona の時間の反復測定、精度差の信頼区間。

原稿の差し替え案(英語)は `report/final_v131/figS6_pamona_manuscript_notes.md`。
