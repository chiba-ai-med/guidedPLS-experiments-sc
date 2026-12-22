# 報告事項メモ (guidedPLS 1.3.1 差分再計算, 2026-12-22)

詳細は `summary.md`。ここは共著者・原稿に伝えるべき点と、判断待ちの点だけ。

## 伝えるべき結果

1. 有効成分のみの条件 (`gpls_rank`, `gpls_raw`, aggregated PCA 4 種、510 評価) は 1.3.1 で再現。予測ラベル・評価値・95% CI は旧と同一。
2. 全成分を使う条件 (`gpls` 85, `gpls_gam` 71 評価、通常解析 4 条件) は再現しない。原因は null 成分 (特異値ほぼ 0) の向きが SVD と QR で異なること。有効成分に限れば予測の不一致は 0。原因不明の差は無い。
3. 数値の変化: PBMC g5 `gpls` 0.6141 → 0.6095、通常解析 PBMC 0.6162 → 0.6096、Organogenesis stage_germlayer 0.1680 → 0.1581。個別シナリオでは最大 0.10 動く。全一覧は `values_to_replace.csv`。結論の方向は変わらない。
4. QR の実測 (同一環境 svd 対 qr、各 3 回): fit 関数 PBMC 27 倍 / BMMC 117 倍、プロセス全体 5.6 倍 / 18 倍、最大 RSS 2.4 倍 / 7.5 倍。1.2.0 と 1.3.1 `solver="svd"` は同じ。
5. `aggrPCA()` は旧ローカル実装より遅い (PBMC 0.80 s 対 0.47 s)。

6. 計算時間・メモリの図 (1.3.1 版) を `plot/Figures/` に追加 (`*_v1.3.1.png`、既存図は未変更)。PBMC: gPLS 49 s / 2.8 GB (旧 108 s / 4.3 GB) で 4 手法中最速・最小メモリ。内訳は `plot/Figures/figure_index.md`。
7. 全成分の予測は実行環境にも依存する: 同じ 1.3.1 QR でも conda (OpenBLAS 0.3.30) とコンテナ (0.3.32) で通常解析の予測が PBMC 1,701 / 10,000、Organogenesis stage 6,190 / 9,977 細胞で異なった。null 成分が原因と考えられるが、この組については未検証。

8. Pamona を PBMC 全数 (10,000 + 10,000 核) で実行 (2026-12-22、`output/pamona_full/`、既存の 3,000 核の結果は不変)。guide を prior: 正解率 0.679 (3,000 核では 0.767)、1,595 s、19.8 GB。prior なし: 0.600、2,094 s、19.1 GB。5 手法の棒グラフと UMAP を `plot/Figures/` に追加。`report/revision/RESULTS.md` などの「全数では未実行」「0.767」の記述は未更新。

## 判断待ち (未対応)

- 全成分 gPLS の値を新しい値に差し替えるか、本文・Response を `gpls_rank` (null 成分を除く) に寄せるか。全成分の値はソルバー依存で再現性が無い。
- 「aggregated PCA は gPLS の約 1/13 の計算時間 (BMMC 約 6 秒 対 約 80 秒)」は QR では成り立たない (fit 0.10 s 対 0.23 s)。該当: `report/revision/RESULTS.md`, `report/revision/RESPONSE_DRAFT.md`, `docs/revision_summary.md`, `CLAUDE.md`。
- 通常解析の精度・UMAP の図と原稿の数値は旧版のまま (時間・メモリの図だけ 1.3.1 版を追加済み)。精度を差し替えるなら図の再生成が必要。

## 留保・注意

- 旧結果の guidedPLS は 1.2.0 と推定 (実行ログに版の記録なし、ライブラリ導入日時 2026-05-30 から判断)。
- 速度測定は無負荷ではない (別セッションにより load 2〜4)。3 回のばらつきは中央値の 3% 以下。
- seed 42 のみ。

## 作業中の出来事 (要確認)

- 再計算中、同じマシンで別セッションが同種の snakemake を実行していた。
- ディスク残量逼迫のため `/tmp/rootfs-*` (singularity の展開先) を削除した。うち `/tmp/rootfs-203956541` (4.3 GB、12:58 作成) は別セッションのものだった可能性がある。影響は未確認。
- 共有 conda env `snakemake` の singularity が 13:03 に 3.8.6 → 2.4.2 に入れ替わった (こちらの操作ではない)。この env では現在 `--use-singularity` が動かない。速度測定は env `pot_0.9.4` の singularity 3.8.6 を使用。
- コンテナは `envs/sif/guidedpls_e6c1678_sandbox` (5.3 GB、git 管理外) に展開して使用。ルート FS の空きは約 5 GB。
