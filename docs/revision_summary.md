# 査読対応サマリ(single-cell ベンチマーク、BIOINF-2026-2613)

最終確認日: 2026-12-09。数値はすべて `report/revision/tables/*.csv` から取ったもの。
詳細は `report/revision/RESULTS.md`(結果)、`report/revision/DESIGN.md`(設計と監査)、
`report/revision/RESPONSE_DRAFT.md`(Response to Reviewers の英語案と内部メモ)。

精度は断りのない限り kNN label transfer(k = 11)の RNA→ATAC accuracy。角括弧は bootstrap 95 % CI。

## 1. 追加実験の目的と実験条件

| 解析 | 目的 | 状態 |
|---|---|---|
| A. ドナー評価 | 既存の PBMC ベンチマークは単一ドナー・同一核。別ライブラリ・別ドナーでの性能を測る | 完了(BMMC、70 シナリオ) |
| B. metadata-only / Metadata-aggregated PCA baseline | guide だけで得られる精度と、より単純な guide 利用法との差を測る | 完了(PBMC + BMMC 全シナリオ) |
| C. Pamona | 査読者指定の競合手法を実際に実行して比較する | 完了(PBMC は 3,000 細胞サブセット、BMMC は全 70 シナリオ) |
| D. 粒度・rank・クラス不均衡 | guide のカテゴリ数と class size の影響を測る | 完了 |

共通条件:

- ワークフロー: `workflow/revision.smk`(target `revision`)。パラメータと seed は `config/config.yaml` の `revision:`。
- seed は 42 のみ(細胞サブサンプリング、シナリオ抽出、bootstrap、各手法の乱数)。複数 seed での反復はしていない。
- 評価: kNN(k = 11、多数決)を RNA→ATAC と ATAC→RNA の両方向で実施。accuracy、balanced accuracy、macro-F1、ARI、NMI、FOSCTTM(同一核のシナリオのみ)。
- 不確実性: シナリオ内はクエリ細胞の bootstrap 95 % CI(B = 1,000)、シナリオ間は平均 ± SD と対応のある差の bootstrap CI。p 値は計算していない(シナリオが batch を共有し独立でないため)。
- 計算時間と最大メモリは Snakemake の `benchmark:` で記録。
- 全 1,218 評価(シナリオ × guide × 手法)が完了、失敗 0 件、欠損値 0 件。Snakemake の dry-run で未実行ジョブなし。

## 2. データセット、比較手法、評価指標

### データセット

| データ | 内容 | 用途 |
|---|---|---|
| PBMC(10x 10k Multiome) | **1 ドナー、RNA と ATAC は同一の 10,000 核**。評価ラベル 11 細胞型(RNA クラスタ由来)、guide は 5 lineage | B、C、D |
| BMMC(GSE194122) | データセット全体は 10 ドナー・4 施設・13 batch。**使用したのは 4,000 核以上の 11 batch = 8 ドナー・4 施設**(ドナー 6、7 の batch は核数不足で実行前に除外)。評価ラベル 22 細胞型(著者注釈)、guide は 6 lineage | A、D |

BMMC のシナリオ(各 2,000 + 2,000 核):

| クラス | RNA | ATAC | シナリオ数 |
|---|---|---|---|
| 同一細胞 | batch b の S1 | 同じ S1 | 11 |
| 同一ドナー・別細胞(同一ライブラリ) | S1(b) | S2(b) | 11 |
| 同一ドナー・別施設 | S1(a) | S2(b) | 8(全組合せ) |
| 別ドナー・同施設 | S1(a) | S2(b) | 20(全組合せ) |
| 別ドナー・別施設 | S1(a) | S2(b) | 20(seed 42 で抽出) |

PBMC の追加シナリオ: `PBMC_balanced`(各 guide クラスを 457 細胞以下に)、`PBMC_mismatchT`(ATAC 側だけ T 細胞を 20 % に)。

### 比較手法

| 手法 | guide | feature link | 備考 |
|---|---|---|---|
| `gpls` | 使う | なし | `guidedPLS()` 既存どおり(I 成分、モダリティ別 z-score) |
| `gpls_rank` | 使う | なし | 数値的に null な成分を除いた I−1 成分 |
| `gpls_raw` | 使う | なし | I−1 成分、z-score なし(後処理を揃えるための条件。aggregated PCA の最初の結果を見た後に追加) |
| `aggpca`、`aggpca_ls` | 使う | なし | Metadata-aggregated PCA。sim の `fit_aggpca()` と同じ定式化(小サブセットでスコアが 6e-15 以内で一致)。`_z` はモダリティ別 z-score 付き |
| `meta_majority` | 使う | なし | guide のみ: guide クラス内で最頻の参照細胞型を予測 |
| `centroid`、`pca_procrustes`、`pca` | 使う / 使う / 使わない | なし | クラス集約プロファイルへの射影、PCA + Procrustes、未整列 PCA(負の対照) |
| `pamona`、`pamona_noprior` | 使う(prior、γ = 0.5)/ 使わない | なし | Pamona 0.1.0 を無改変で実行 |
| `seurat`、`harmony`、`scanorama` | 使わない | gene activity | 既存スクリプトのまま |
| `gpls_gam`、`gpls_classmean`、`gpls_classsqrt` | 使う | GAM / なし / なし | 探索的条件と class size 正規化の変法(パッケージ定義は変更していない) |

実施していないもの:

- **guided-CCA**: 比較対象から除外。12/8 に実行した PC 空間版 `gcca`(独自派生)はコードと出力を保存し、数値は `report/revision/tables/archive/` に内部記録として分離。ワークフローの実行対象ではなく、比較表・図にも含まれない。
- **Multi-block PLS**: 実施していない。
- JIVE / LMF / MOCSS、第 2 の PBMC ドナー、Pamona の PBMC 全 10,000 細胞での実行。

## 3. 主要な結果

### PBMC(guide = 5 lineage、10,000 核)

| 手法 | RNA→ATAC [95 % CI] | ATAC→RNA | balanced acc. | FOSCTTM | 時間 (s) | メモリ (MB) |
|---|---|---|---|---|---|---|
| seurat | 0.867 [0.860, 0.873] | 0.896 | 0.833 | 0.116 | 97 | 7,922 |
| gpls_rank | 0.644 [0.635, 0.653] | 0.591 | 0.507 | 0.172 | 232 | 3,685 |
| aggpca_ls | 0.633 [0.624, 0.642] | 0.639 | 0.623 | 0.128 | 28 | 691 |
| gpls(既存どおり) | 0.614 [0.604, 0.624] | 0.590 | 0.435 | 0.205 | 232 | 3,685 |
| aggpca | 0.611 [0.602, 0.621] | 0.656 | 0.646 | 0.132 | 33 | 550 |
| meta_majority(guide のみ) | 0.566 [0.556, 0.575] | 0.566 | 0.455 | – | – | – |
| pca_procrustes | 0.547 | 0.678 | 0.356 | 0.189 | 62 | 1,552 |
| gpls_raw | 0.535 | 0.501 | 0.407 | 0.282 | 377 | 3,685 |
| scanorama | 0.476 | 0.837 | 0.425 | 0.098 | 85 | 5,860 |
| harmony | 0.317 | 0.854 | 0.422 | 0.259 | 61 | 8,537 |
| pca(未整列) | 0.020 | 0.032 | 0.016 | 0.549 | 78 | 1,650 |

- PBMC の計算時間は並列負荷下の記録値で、目安にとどまる。guided-PLS の 232 秒は 26 ジョブ並列時の値(単独実行では約 76 秒)、`gpls_raw` の 377 秒と aggregated PCA の値は 12/9 の最大 12 ジョブ並列時の値(同じ計算の初回実行では 16〜19 秒)。
- guided-PLS は guide のみの baseline を 5〜8 ポイント上回るが、Seurat より 22〜25 ポイント低い。
- Metadata-aggregated PCA は RNA→ATAC で guided-PLS と同等、ATAC→RNA・balanced accuracy・FOSCTTM では上。記録上の計算時間は 22〜33 秒対 232 秒、メモリは約 1/5(0.55〜0.83 GB 対 3.7 GB)。負荷条件が揃った比較は BMMC(§5)を参照。
- guided-PLS は z-score なし(`gpls_raw`)だと guide のみを下回る(0.535 対 0.566)。

### 既存 PBMC ベンチマークの監査で分かったこと

- `guidedPLS()` は I クラスに対して I 成分を返すが、行列の rank は I−1。最後の成分は特異値が先頭の約 1e-11 倍で、方向は任意(2 回の実行間の相関 0.82)。
- 既存の評価は RNA→ATAC の一方向のみだった。
- `plot/Figures/paper_takeaway.md` 第 6 項の「guide のみ約 0.30」は、この baseline(0.566)では再現されない(未修正)。

## 4. Pamona との比較

PBMC(同じ 3,000 + 3,000 核で全手法を再評価):

| 手法 | RNA→ATAC [95 % CI] | ATAC→RNA |
|---|---|---|
| seurat | 0.835 [0.822, 0.848] | 0.880 |
| pamona(guide を prior に) | 0.767 [0.751, 0.782] | 0.798 |
| aggpca_ls | 0.647 [0.630, 0.664] | 0.634 |
| gpls_rank | 0.629 [0.612, 0.647] | 0.595 |
| gpls | 0.619 [0.601, 0.638] | 0.589 |
| meta_majority | 0.580 [0.563, 0.596] | 0.566 |
| pamona(prior なし) | 0.571 [0.553, 0.589] | 0.604 |

BMMC(全 2,000 + 2,000 核、シナリオ平均):

| 手法 | 同一細胞 | 同一ドナー・別細胞 | 同一ドナー・別施設 | 別ドナー・同施設 | 別ドナー・別施設 |
|---|---|---|---|---|---|
| pamona(prior) | 0.609 | 0.600 | 0.409 | 0.408 | 0.325 |
| gpls_rank | 0.649 | 0.650 | 0.477 | 0.478 | 0.397 |
| meta_majority | 0.618 | 0.617 | 0.559 | 0.561 | 0.491 |

- PBMC では、同じ guide を prior に使う Pamona が guided-PLS を約 14 ポイント上回る。prior なしでは guide のみと同水準。
- BMMC では逆に、Pamona は全クラスで guided-PLS を下回り、別ライブラリ条件では比較した手法の中で最も低い。
- Pamona は 3,000 細胞で 155 秒。メモリは細胞数の 2 乗、時間は 3 乗で増えるため PBMC 全細胞では実行していない。内部の乱数 seed は 666 に固定されている。

## 5. ドナー評価(BMMC)の結果

RNA→ATAC accuracy の平均 ± SD:

| 手法 | 同一細胞 (11) | 同一ドナー・別細胞 (11) | 同一ドナー・別施設 (8) | 別ドナー・同施設 (20) | 別ドナー・別施設 (20) |
|---|---|---|---|---|---|
| seurat | 0.763 ± 0.039 | 0.756 ± 0.039 | 0.673 ± 0.067 | 0.613 ± 0.079 | 0.551 ± 0.102 |
| aggpca_ls | 0.672 ± 0.040 | 0.670 ± 0.038 | 0.581 ± 0.045 | 0.579 ± 0.049 | 0.517 ± 0.095 |
| aggpca | 0.645 ± 0.051 | 0.635 ± 0.043 | 0.563 ± 0.044 | 0.530 ± 0.092 | 0.504 ± 0.095 |
| gpls_rank | 0.649 ± 0.063 | 0.650 ± 0.052 | 0.477 ± 0.073 | 0.478 ± 0.100 | 0.397 ± 0.095 |
| gpls | 0.634 ± 0.058 | 0.644 ± 0.052 | 0.477 ± 0.071 | 0.466 ± 0.100 | 0.383 ± 0.100 |
| meta_majority | 0.618 ± 0.066 | 0.617 ± 0.067 | 0.559 ± 0.059 | 0.561 ± 0.085 | 0.491 ± 0.094 |
| pamona | 0.609 ± 0.075 | 0.600 ± 0.057 | 0.409 ± 0.066 | 0.408 ± 0.075 | 0.325 ± 0.085 |
| harmony | 0.552 ± 0.118 | 0.529 ± 0.128 | 0.521 ± 0.083 | 0.490 ± 0.093 | 0.424 ± 0.135 |
| scanorama | 0.539 ± 0.125 | 0.515 ± 0.141 | 0.432 ± 0.132 | 0.466 ± 0.080 | 0.387 ± 0.133 |

同じクエリ細胞で参照ライブラリだけを替えたときの差(同一ライブラリ比、悪化したシナリオ数 / 全数):

| 手法 | 同一ドナー・別施設 | 別ドナー・同施設 | 別ドナー・別施設 |
|---|---|---|---|
| gpls_rank | −0.164 [−0.212, −0.116]、8/8 | −0.177 [−0.222, −0.135]、20/20 | −0.248 [−0.290, −0.207]、20/20 |
| aggpca_ls | −0.076 [−0.104, −0.047]、8/8 | −0.095 [−0.119, −0.071]、20/20 | −0.148 [−0.205, −0.095]、20/20 |
| seurat | −0.088 [−0.125, −0.052]、8/8 | −0.143 [−0.180, −0.110]、20/20 | −0.212 [−0.256, −0.173]、20/20 |
| meta_majority | −0.038 [−0.068, −0.014]、8/8 | −0.062 [−0.085, −0.038]、18/20 | −0.119 [−0.179, −0.072]、20/20 |

guide のみとの差(`gpls_rank − meta_majority`): 同一細胞 +0.031 [−0.001, +0.061]、同一ドナー・別細胞 +0.032 [+0.002, +0.058]、同一ドナー・別施設 −0.081 [−0.147, −0.016]、別ドナー・同施設 −0.083 [−0.134, −0.033]、別ドナー・別施設 −0.094 [−0.153, −0.027]。

`aggpca_ls − gpls_rank`: 同一ライブラリ内 +0.021〜+0.024、別ライブラリ +0.100〜+0.120(全クラスで CI が 0 を含まない)。後処理を揃えた比較でも aggpca_ls が上(生スコア同士 +0.11〜+0.13、z-score 同士 +0.01〜+0.04)。

要点:

- 同一細胞と同一ライブラリの別細胞では差がない(guided-PLS で +0.001 [−0.009, +0.012])。PBMC の結果は「同一核だから」得られたものではない。
- RNA と ATAC が別ライブラリになると、guided-PLS は 16〜25 ポイント下がり、3 つの別ライブラリ条件すべてで guide のみを下回る。低下幅は Seurat の約 2 倍。
- 同じドナーの別施設(−0.16)と別ドナーの同施設(−0.18)で低下幅がほぼ同じ。低下はドナーの違いだけでなく、ライブラリ・施設・細胞組成の違いによる。これらは分離できていない。
- Seurat は RNA→ATAC で全クラス最上位。ATAC→RNA では別ドナーの 2 クラスで aggpca_ls が Seurat を上回る(0.635 / 0.575 対 0.549 / 0.443)。
- balanced accuracy では guided-PLS は全クラスで guide のみ以上(例: 別ドナー・別施設 0.305 対 0.297)。`meta_majority` は guide クラスごとに 1 細胞型しか予測しないため。
- 計算コスト(70 シナリオ平均): aggregated PCA は 1 シナリオ約 6 秒・0.2 GB、guided-PLS は約 80 秒・2.5 GB、Pamona は約 93 秒・0.7 GB、Seurat は約 25 秒・1.2 GB。

## 6. 感度解析の結果

### guide の粒度(PBMC、同一細胞)

| guide(クラス数) | 数値 rank | effective rank | gpls | gpls_rank | aggpca_ls | guide のみ | FOSCTTM gpls_rank |
|---|---|---|---|---|---|---|---|
| 2 | 1 | 1.00 | 0.320 | 0.360 | 0.476 | 0.434 | 0.237 |
| 3 | 2 | 1.98 | 0.397 | 0.475 | 0.513 | 0.518 | 0.206 |
| 5(論文の設定) | 4 | 2.30 | 0.614 | 0.644 | 0.633 | 0.566 | 0.172 |
| 7 | 6 | 2.63 | 0.827 | 0.832 | 0.807 | 0.723 | 0.075 |
| 11(= 評価ラベル) | 10 | 3.09 | 0.922 | 0.924 | 0.920 | 1.000 | 0.054 |
| 17(RNA クラスタ) | 16 | 3.18 | 0.947 | 0.955 | 0.905 | 1.000 | 0.068 |

BMMC(`BMMC_paired_s1d1`、3 / 6 / 10 / 22 クラス): gpls 0.373 / 0.658 / 0.803 / 0.985、aggpca_ls 0.421 / 0.674 / 0.823 / 0.952、guide のみ 0.402 / 0.574 / 0.735 / 1.000。

- 数値 rank は常に I−1。effective rank の伸びは緩やか(I が 2 から 17 で 1.0 から 3.2)。
- 精度は粒度とともに上がるが、guide 自体が評価ラベルの情報を多く持つようになることが主因。guide のみとの差は I ≤ 3 で負、I = 5〜7 で +0.05〜+0.10。
- ラベルを使わない FOSCTTM も粒度とともに改善する(0.24 から 0.05)。
- 成分数: null 成分を加えると I ≤ 7 で精度が下がる(5 クラス: 0.572 → 0.644 → 0.614)。

### クラス不均衡(PBMC、5 lineage。クラスサイズ 5,137 / 3,544 / 839 / 457 / 23)

| 条件 | 集約方法 | RNA→ATAC | ATAC→RNA | balanced acc. |
|---|---|---|---|---|
| 元の組成 | class sum(パッケージ) | 0.614 | 0.590 | 0.435 |
| 元の組成 | ÷ √n(変法) | 0.602 | 0.647 | 0.580 |
| 元の組成 | class mean(変法) | 0.422 | 0.606 | 0.566 |
| 元の組成 | aggpca_ls | 0.633 | 0.639 | 0.623 |
| balanced | class sum | 0.731 | 0.749 | 0.463 |
| balanced | aggpca_ls | 0.792 | 0.776 | 0.613 |
| ATAC のみ T 細胞 20 % | class sum | 0.654 | 0.569 | 0.418 |
| ATAC のみ T 細胞 20 % | aggpca_ls | 0.730 | 0.620 | 0.622 |

- パッケージは class sum で集約するため、大きい 2 クラスが第 1・第 2 成分を支配する(特異値比 1 : 0.77 : 0.055 : 0.012)。
- class size で正規化すると balanced accuracy は上がるが、class mean では全体の accuracy が下がる(0.614 → 0.422)。どちらの変法も一様には優れない。
- balanced / mismatch 条件の絶対値は元の組成と比較できない(クエリ組成が違う。guide のみは 0.779 / 0.750 で guided-PLS を上回る)。
- BMMC での class mean 対 class sum は 1 batch のみ(0.672 対 0.658)で、一般化はできない。

## 7. 学習データと評価データの分離

確認したこと:

- BMMC の S1 と S2 は全 11 batch で重複 0。同一細胞クラス以外の 59 シナリオで RNA と ATAC の核の重複は 0。
- 別ドナーの 40 シナリオはすべて RNA と ATAC のドナーが異なり、同一ドナー・別施設の 8 シナリオはすべて batch が異なる。
- どの手法もクエリ細胞の評価ラベル(細胞型)を読まない。HVG、TF-IDF、ピーク選択は教師なしで、シナリオごとに再計算している。

評価の性質として明記が必要な点(リークではないが、解釈に影響する):

- **guide は評価ラベルの粗視化**であり、クエリ細胞の guide も手法に与えられる(手法の前提)。そのため精度の一部は guide だけで得られる。これを `meta_majority` で定量化している。
- **評価は transductive**。guided-PLS、aggregated PCA、Pamona はクエリ(ATAC)細胞を含めて学習する。「あるドナーで学習したモデルを未見ドナーに適用する」形の hold-out ではなく、「RNA と ATAC が別ドナー由来」という条件での評価である。
- PBMC は単一ドナー・同一核なので、いかなる意味でも hold-out ではない。

## 8. 結果から支持される主張

- guided-PLS は feature link(gene activity)なしで、guide のみの baseline を上回る統合ができる。ただし同一ライブラリ内に限る(PBMC +0.05〜+0.08、BMMC +0.03)。
- 同一ライブラリ内の結果は、同一核でなく別の核でも再現される。
- guide が細かいほど、ラベル精度だけでなく細胞レベルの対応(FOSCTTM)も改善する。
- guided-PLS の有効成分数は I−1 であり、null 成分を除くと精度が上がる(PBMC 0.614 → 0.644)。
- guided-PLS は Pamona より BMMC の全条件で高精度で、計算量の増え方も緩やか。
- Harmony と Scanorama は方向依存が大きい(PBMC で 0.32 / 0.48 対 0.85 / 0.84)。一方向だけの数値は不十分。

## 9. 結果から支持されない主張と限界

支持されない主張:

- 「guided-PLS は既存手法より高精度」。Seurat は検証した全条件で上。
- 「guided-PLS は単純な guide 利用法より高精度」。Metadata-aggregated PCA (LS) は全条件で同等以上、別ライブラリでは +0.10〜+0.12 で、計算も軽い。
- 「guided-PLS はドナーやライブラリをまたいで頑健」。別ライブラリでは guide のみを下回る。
- 「guided-PLS は Pamona より高精度」と一般化すること。PBMC では Pamona が約 14 ポイント上。
- 「PBMC ベンチマークは独立サンプルでの評価」。単一ドナー・同一核である。
- class size 正規化で一様に改善する、という主張。

限界:

- 別ドナーの根拠は骨髄(BMMC)であり PBMC ではない。BMMC 内の対比だけが解釈できる。
- ドナー効果は細胞組成・ライブラリ効果と交絡している。シナリオは batch を共有し独立ではない。
- 使用ドナーは 8 人(データセットの 10 人のうち)。
- seed は 42 のみ。ばらつきは batch・ドナー対の間と細胞の bootstrap によるもので、seed 間ではない。
- Pamona の PBMC は 3,000 細胞サブセット。
- BMMC の baseline は著者提供の gene activity を使用(Signac で再計算していない)。
- 主要な表は、aggregated PCA が生スコア、guided-PLS が z-score(それぞれの元の pipeline どおり)。残りの組合せは `RESULTS.md` §4 と `all_metrics.csv` にある。
- 12/9 実行分(`gpls_raw` など)の計算時間は並列負荷で膨らんでいる。

## 10. 論文に掲載可能な図表

図(`report/revision/figures/`):

| ファイル | 内容 |
|---|---|
| `A_donor_scenarios.png` | BMMC、12 手法 × 5 シナリオクラスの精度(各点が 1 シナリオ) |
| `B_pbmc_methods.png` | PBMC、全手法の精度と CI、guide のみの水準 |
| `D_granularity_pbmc.png` | PBMC、guide 粒度別の精度・FOSCTTM・特異値スペクトル |
| `D_components_sweep_pbmc.png` | PBMC、使用成分数と精度 |

表(`report/revision/tables/`):

| ファイル | 内容 |
|---|---|
| `B_pbmc_methods.csv` | PBMC の全手法(全細胞と Pamona サブセット) |
| `A_donor_summary.csv` | BMMC、クラス × 手法の平均・SD |
| `A_donor_paired_diff.csv` | 同一クエリ細胞での対応のある差 |
| `A_method_vs_metadata_only.csv` | 各手法 − guide のみ |
| `A_aggpca_vs_gpls.csv` | aggregated PCA − guided-PLS(後処理別) |
| `D_granularity.csv`、`D_imbalance.csv` | 粒度と不均衡 |
| `rank_spectrum.csv`、`dims_sweep.csv` | 特異値スペクトル、成分数別の精度 |
| `scenarios.csv` | シナリオの定義と組成差 |
| `all_metrics.csv` | 全 1,218 評価の全指標 |

図は作業用の体裁で、手法名が内部名のまま。掲載時はラベルの整形と alt-text が必要。論文中の図表番号は未定。

## 11. 対応する査読コメント

決定レターのコメント番号との対応は未確定(`RESPONSE_DRAFT.md` の見出しは仮)。内容からの対応は次のとおり。

| 査読コメントの内容 | 対応する結果 | Response 案 |
|---|---|---|
| Reviewer 2: metadata-only baseline | §3、§5 | 1.1 |
| Reviewer 2: guided-CCA(例示) | 本リポジトリでは比較していない。根拠は sim リポジトリ | 1.2 |
| Multi-block PLS(どのコメントかは要確認) | 実験なし | 1.3 |
| Reviewer 2(と Reviewer 1): 同一ドナーの PBMC、別ドナーでの評価 | §5、§7 | 1.4 |
| Reviewer 2: Pamona | §4 | 1.5 |
| Reviewer 1: 粒度と成分数。Reviewer 2: class size 正規化 | §6 | 1.6 |
| Reviewer 1 minor: seed。Reviewer 2: k・方向・指標。Reviewer 3: エラーバー | §1 | 1.7 |
| Reviewer 3: なぜ Seurat でなく guided-PLS か | §3、§5、§8、§9 | 1.8 |

## 12. 未完了事項

このリポジトリで予定していた実験はすべて完了しており、追加の計算は残っていない。残っているのは判断と執筆。

- **guided-PLS の位置づけ(著者判断)**: Metadata-aggregated PCA が同等以上かつ軽量という結果に対し、本文と Response 1.1 / 1.8 でどう位置づけるか。aggregated PCA に対する guided-PLS 固有の利点を示すデータは、このリポジトリにはない。
- null 成分を除く扱い(`gpls_rank`)を本文に採用するかの判断。
- `plot/Figures/paper_takeaway.md` 第 6 項の「guide のみ約 0.30」の修正(0.566 と合わない)。
- Response 1.2 で引用している sim の数値を、投稿前に sim リポジトリの表と照合する。
- 査読コメント番号と図表番号の確定、掲載用の図の整形、alt-text、Zenodo DOI。
- 任意: 複数 seed での反復(約 1.5 時間 / seed)、Pamona の PBMC 全細胞実行。どちらも実施していない。
