# guidedPLS 1.3.1 での差分再計算 (2026-12-22)

状態: 再計算、新旧照合、速度・メモリ測定とも完了。

## 1. 環境と旧版

- 新: guidedPLS 1.3.1。コンテナ `ghcr.io/rikenbit/guidedpls:e6c1678` (リリース v1.3.1 のコミット。`v1.3.1` タグのイメージは無い)。R-devel r91103、OpenBLAS 0.3.32、2 スレッド。再計算した全 fit の `info.json` で版とライブラリ位置を確認 (`env/`)。
- 旧: conda `r-guidedpls` の guidedPLS 1.2.0 (R 4.5.1、OpenBLAS 0.3.30)。**旧実行ログに版の記録は無く**、ライブラリの導入日時 (2026-05-30) と出力日時からの推定。
- 旧結果は変更していない (`old_reference/*.sha256`、再計算後に全ファイル一致を確認)。新出力は `output/v1.3.1/`、表は `report/v1.3.1/` のみ。

## 2. 対象と完了件数 (`targets.csv`)

- 査読対応: 1,218 評価のうち 666 評価 (fit 323 件) を再計算、全件完了。残り 552 評価は旧値を流用し、統合表で行が同一であることを確認 (`revision/merge_checks.csv`)。
- 通常解析: PBMC germlayer、Organogenesis stage / germlayer / stage_germlayer の 4 条件、全件完了。
- 呼び出し: `guidedPLS(..., cortest=FALSE, sumcor=FALSE, solver="qr")`、`aggrPCA(k=旧成分数, proj="unit"|"ls")`。評価定義・seed・近傍数は旧と同じ。

## 3. 新旧照合

事前の小規模対照 (`control/`): 1.2.0 と 1.3.1 `solver="svd"` は全段階でビット一致。`solver="qr"` は非 null 成分が許容内、null 成分の loading のみ別方向。`aggrPCA` unit は旧ローカル実装とビット一致、ls は 1.6e-15 以内。

| 分類 | 件数 | 内容 |
|---|---|---|
| 完全一致 | 0 | (スコアは丸め差あり) |
| 数値許容内・符号や基底のみ | 510 評価 | gpls_rank, gpls_raw, aggpca, aggpca_z, aggpca_ls, aggpca_ls_z (@pamonacells 含む)。スコア差 ≤ 1.9e-12、**予測ラベル・評価値・95% CI・dims sweep は旧と同一** |
| 予測や評価値に差あり | 156 評価 + 通常解析 4 条件 | gpls 84、gpls@pamonacells 1、gpls_gam 71 (全成分を使う条件) |
| 未検証 | 0 | |

- 差の原因: `guidedPLS()` は I クラスに I 成分を返すが rank は I−1 (通常解析の stage_germlayer は null 2 成分)。null 成分 (特異値 旧 ~1e-11、新 ~1e-28) の方向は任意で SVD と QR で異なり、モダリティ別 z-score 後に kNN に入る。
- 根拠: 156 評価と通常解析 4 条件のすべてで、**非 null 成分だけに制限すると予測の不一致は 0**。非 null の特異値・loading・スコアは全件許容内 (`revision/diff_loadings_full_precision.csv`、`main/diff_main_analysis.csv`)。原因不明の差は無い。
- 全成分での差の大きさ (RNA→ATAC の予測不一致率): gpls 平均 24% (最大 63%)、gpls_gam 平均 25%。accuracy の差は平均 +0.008 / +0.010、個別シナリオで最大 0.101 (BMMC_x_s1d3_s1d1/g6: 0.3515 → 0.4525)。95% CI が重ならないのは gpls 9、gpls_gam 7 評価。

## 4. 論文・Response の数値 (全一覧: `values_to_replace.csv`)

変わらない: gpls_rank 0.6439、aggpca 0.6114、aggpca_ls 0.6334、gpls_raw、および再計算対象外の全手法。

| 箇所 | 旧 (1.2.0) | 新 (1.3.1 QR) |
|---|---|---|
| PBMC g5 gpls RNA→ATAC / ATAC→RNA / FOSCTTM | 0.6141 / 0.5897 / 0.2053 | 0.6095 / 0.5927 / 0.2143 |
| PBMC g5 gpls_gam RNA→ATAC / ATAC→RNA | 0.5648 / 0.6438 | 0.5553 / 0.6353 |
| BMMC gpls RNA→ATAC 平均 (同一細胞 / 同一ドナー同一施設 / 同一ドナー別施設 / 別ドナー同一施設 / 別ドナー別施設) | 0.634 / 0.644 / 0.477 / 0.466 / 0.383 | 0.639 / 0.641 / 0.489 / 0.480 / 0.395 |
| BMMC aggpca_ls − gpls (別ライブラリ 3 区分) | +0.104 / +0.112 / +0.133 | +0.092 / +0.098 / +0.122 |
| 通常解析 PBMC gPLS accuracy | 0.6162 | 0.6096 |
| 通常解析 Organogenesis stage / germlayer / stage_germlayer | 0.0247 / 0.0746 / 0.1680 | 0.0268 / 0.0778 / 0.1581 |

結論への影響: 方向は変わらない (同一ライブラリでは guide のみをわずかに上回り CI は 0 をまたぐ、別ライブラリでは下回る、aggpca_ls ≥ gPLS、Seurat が上)。ただし全成分の gPLS の値は null 成分の任意方向に依存し、ソルバーを替えるだけで上記の幅で動く。本文の値として再現性があるのは非 null 成分のみの `gpls_rank`。

## 5. 速度・メモリ (`benchmark/`)

測定条件: 同一マシン (Xeon Gold 6226R, 32 コア)、同一入力 (dgCMatrix)、4 スレッド固定、測定ごとに別 R プロセス、小サブセットでウォームアップ後、順序を交互にして各 3 回。**無負荷ではない**: 別セッションの負荷が残り、load average は開始時 2.1、終了時 4.1。3 回のばらつきは小さい (IQR は中央値の 3% 以下)。生データ `bench_raw.csv`、要約 `bench_summary.csv`、比 `bench_ratios.csv`。

事前見積り: SVD 経路の密行列 M は PBMC 3000×35986 で 0.86 GB、BMMC (g6) でも数百 MB 規模で、どちらも実行可能と判断して測定した。

### (b) 同一環境での `solver="svd"` 対 `"qr"` (主たる根拠。コンテナ、guidedPLS 1.3.1)

| 条件 | fit 関数 中央値 (3 回) | プロセス全体 | 最大 RSS |
|---|---|---|---|
| PBMC_paired/g5 svd | 32.8 s (32.8; 33.6; 32.6) | 38.6 s | 3,778 MB |
| PBMC_paired/g5 qr | 1.21 s (1.21; 1.23; 1.21) | 6.9 s | 1,603 MB |
| **PBMC 比 (svd / qr)** | **27.1 倍** | 5.6 倍 | 2.4 倍 |
| BMMC_paired_s1d1/g6 svd | 26.7 s (26.4; 26.7; 26.7) | 28.0 s | 2,540 MB |
| BMMC_paired_s1d1/g6 qr | 0.23 s (0.23; 0.22; 0.23) | 1.6 s | 337 MB |
| **BMMC 比 (svd / qr)** | **117 倍** | 18.0 倍 | 7.5 倍 |

conda 環境 (R 4.5.1 / OpenBLAS 0.3.30) でも同じ傾向: fit 23.1 倍 (PBMC)、109 倍 (BMMC)。プロセス全体の比が小さいのは入力の読み込み (PBMC 約 5.5 s) が共通にかかるため。

- 旧 1.2.0 `guidedPLS()` と 1.3.1 `solver="svd"` は時間・メモリとも同じ (比 0.99〜1.00)。差はソルバーによるもので、版の違いによるものではない。
- `aggrPCA()` は旧ローカル実装より**遅い**: fit 0.80 s 対 0.47 s (PBMC)、0.10 s 対 0.07 s (BMMC)、最大 RSS も 1.1〜1.3 倍。どちらも 1 s 未満で実用上の差は小さい。

### (a) 前回の実測ジョブ時間との比較 (同条件ではない。参考)

前回は 26 並列・負荷あり、今回はコンテナ・別 R/BLAS。`production_jobs_summary.csv`。

| fit | 旧 wall 中央値 | 新 wall 中央値 | 旧 / 新 | 最大 RSS 旧 → 新 |
|---|---|---|---|---|
| PBMC gpls (8 件) | 222 s | 7.9 s | 28 倍 | 3,696 → 1,618 MB |
| BMMC gpls (76 件) | 78 s | 2.3 s | 34 倍 | 2,461 → 319 MB |
| PBMC aggpca_ls (8 件) | 25.8 s | 6.9 s | 3.7 倍 | 733 → 1,283 MB |
| BMMC aggpca_ls (76 件) | 6.8 s | 2.0 s | 3.5 倍 | 239 → 240 MB |

aggregated PCA の wall 短縮は負荷の違いによるもので、(b) のとおり関数自体は速くなっていない。Response の「BMMC で約 1/13 (約 6 秒 対 約 80 秒)」は QR では成り立たない: QR の gPLS は aggregated PCA と同程度 (fit 0.23 s 対 0.10 s、ジョブ 2.3 s 対 2.0 s)。

## 6. 未解決・注意

- 速度測定は無負荷で行えていない (§5)。比の桁は変わらないと考えるが、厳密な値が必要なら無負荷で再測定する。
- 「aggregated PCA は gPLS の約 1/13 の計算時間」という記述 (RESULTS.md, RESPONSE_DRAFT.md, docs/revision_summary.md, CLAUDE.md) は 1.3.1 QR では当てはまらない。未修正 (判断待ち)。
- 旧版 1.2.0 は推定。
- 再計算中、同じマシンで別セッションが動いており無負荷ではなかった (評価値には影響しない)。共有の `snakemake` env の singularity は 13:03 に 2.4.2 へ入れ替わり、以後は別 env の 3.8.6 を使用。
- 図: `revision/figures/` に新版 4 枚。`plot/Figures/` の手動図と原稿は未変更。

## 7. 再現

README の "Re-computation with guidedPLS 1.3.1" を参照 (`workflow/v131.smk`、ターゲット `v131_runs` → `v131`)。
