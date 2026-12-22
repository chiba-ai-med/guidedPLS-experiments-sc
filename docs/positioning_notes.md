# 論文での位置づけを考えるための材料 (2026-12-22)

検討用メモ。数値はすべてこのリポジトリの実測値で、出典は末尾。単独で読めるように書いてある。

## 前提

- 改訂中の原稿では、guided-PLS (gPLS) と Metadata-aggregated PCA (`aggrPCA`) の両方を提案手法として扱う (どちらも guidedPLS パッケージ 1.3.1 に収録、どちらも線形)。
- 評価は kNN ラベル転移の正解率 (RNA の細胞型ラベルを ATAC 細胞へ、k = 11)。guide は粗いメタデータ (PBMC は 5 区分、BMMC は 6 区分) で、細胞型ラベルは学習に使わない。
- 「guide のみ」= 特徴量を一切使わず、guide 区分ごとの最頻細胞型を答える baseline。

## 数値

### PBMC (単一ドナー、同一核、10,000 核、細胞型 11 種)

| 手法 | 正解率 | 備考 |
|---|---|---|
| Seurat (anchor) | 0.867 | Gene Activity Matrix が必要 |
| Pamona (guide を prior) | 0.679 | 10,000 核全数 (2026-12-22 実行)。3,000 核のサブサンプルでは 0.767 (同じ細胞で gPLS は 0.629) |
| gPLS、有効成分のみ | 0.644 | |
| aggrPCA (LS 射影) | 0.633 | |
| gPLS、全成分 | 0.610 (1.3.1 QR) / 0.614 (1.2.0) | ソルバーや BLAS で動く |
| aggrPCA (unit 射影) | 0.611 | |
| Pamona (prior なし) | 0.600 | 10,000 核全数。3,000 核では 0.571 |
| guide のみ | 0.566 | |
| Scanorama | 0.476 | |
| Harmony | 0.317 | |

### BMMC (8 ドナー / 4 施設、各 2,000 + 2,000 核、guide 6 区分)、条件別の平均

| 条件 | gPLS 全成分 (1.3.1) | aggrPCA (LS) − gPLS | gPLS − guide のみ |
|---|---|---|---|
| 同一細胞 | 0.639 | +0.033 | +0.021 (CI は 0 をまたぐ) |
| 同一ドナー・同一施設 | 0.641 | +0.030 | +0.024 (CI は 0 をまたぐ) |
| 同一ドナー・別施設 | 0.489 | +0.092 | −0.069 |
| 別ドナー・同一施設 | 0.480 | +0.098 | −0.081 |
| 別ドナー・別施設 | 0.395 | +0.122 | −0.097 |

- Seurat は全条件で最も高い。
- Pamona は PBMC では gPLS より高いが、別ライブラリ条件では比較手法の中で最も低い。

### 計算コスト

| | gPLS (1.3.1 QR) | aggrPCA | Seurat | Harmony | Scanorama | Pamona |
|---|---|---|---|---|---|---|
| PBMC ジョブ全体の時間 | 49 s (うち fit 1.2〜1.5 s、残りは入力読み込み) | fit 0.8 s | 97 s | 61 s | 85 s | **1,595 s** (10,000 核全数、約 27 分)。3,000 核では 156 s |
| PBMC 最大メモリ | 2.8 GB | 1.3 GB (fit プロセス) | 7.7 GB | 8.3 GB | 5.7 GB | **19.8 GB** (10,000 核全数)。3,000 核では 1.4 GB |

- QR ソルバーの効果 (同一環境で SVD 対 QR): fit 関数 PBMC 27 倍、BMMC 117 倍、最大メモリ 2.4 倍 / 7.5 倍。
- Pamona はメモリが細胞数の 2 乗、時間が 3 乗で増える。

## 結果から言えること

1. feature link (Gene Activity Matrix や細胞の対応) なしで、guide だけを手がかりに統合できる。
2. 計算が軽い。10,000 核を数十秒、fit だけなら約 1 秒。Seurat / Harmony / Scanorama より速く、メモリも最小。最適輸送の Pamona とは桁が違う。
3. 同一ライブラリでは guide のみを上回る情報を取り出せる (PBMC 0.61〜0.64 対 0.566)。
4. 別ライブラリ条件でも、aggrPCA (LS 射影) は guide のみと同等以上。
5. aggrPCA は値が再現する (1.3.1 でも不変、null 成分の問題がない)。

## 言えないこと・弱い点

1. 精度が高いとは言えない。Seurat は全条件で上、PBMC では guide を prior にした Pamona も上。
2. 全成分の gPLS は、別ライブラリ条件で guide のみを下回る。
3. 全成分の gPLS の値は再現性が弱い。I 区分に対し I 成分を返すが rank は I−1 で、最後の成分の向きは任意。ソルバー (SVD / QR) や BLAS の版で予測の 2 割前後が入れ替わる。有効成分のみなら再現する。
4. PBMC は単一ドナー・同一核なので、ドナーをまたぐ汎化の根拠にはならない (それは BMMC で評価)。
5. PBMC の全数でも、guide を prior にした Pamona (0.679) は gPLS (0.610〜0.644) と aggrPCA (0.611〜0.633) より高い。差は 3,000 核のとき (0.767 対 0.629) より縮む。
6. seed は 42 のみ。

## 考えどころ

- 提案手法群の中で、どちらを前面に出すか。精度と再現性では aggrPCA (LS)、既存原稿の主役は gPLS。
- gPLS の数値を全成分で載せ続けるか、有効成分のみ (`gpls_rank`) に切り替えるか。
- 主張の軸を「精度」ではなく「feature link 不要・軽量・大規模に適用可能」に置く場合、Pamona の計算コストが対比の材料になる: PBMC 全数で gPLS の約 33 倍の時間 (fit だけなら約 1,300 倍)、約 7 倍のメモリを使って、正解率の差は +0.04〜0.07。
- 「線形手法としては健闘」という書き方をするなら、guide のみの baseline との差 (別ライブラリで負ける条件があること) をどう書くか。

## 現状 (2026-12-22 時点)

済んだこと:

- guidedPLS 1.3.1 (QR ソルバー、`aggrPCA()`) で、gPLS / aggrPCA に依存する条件をすべて再計算 (査読対応 666 評価、通常解析 4 条件)。旧結果は保存してある。
  - 有効成分のみの gPLS と aggrPCA は旧結果と一致 (予測ラベルも同一)。
  - 全成分の gPLS は値が変わる (PBMC 0.614 → 0.610、通常解析 0.616 → 0.610、Organogenesis stage_germlayer 0.168 → 0.158)。原因は null 成分の向きで、原因不明の差は無い。
- QR ソルバーの速度測定 (同一環境、各 3 回)。
- Pamona を PBMC 10,000 核全数で実行。
- 図を `plot/Figures/` に追加 (既存図は上書きしていない): PBMC / Organogenesis / BMMC の精度・時間・メモリ、Pamona 入りの 5 手法版、Pamona の UMAP。

判断待ち:

1. 全成分 gPLS の値を新しい値に差し替えるか、本文と Response を有効成分のみ (`gpls_rank`) に寄せるか。
2. gPLS と aggrPCA のどちらを前面に出すか。
3. 図は 4 手法版と Pamona 入り 5 手法版のどちらを使うか。BMMC の図と Pamona の UMAP の Supp 番号。
4. BMMC の精度の図は 70 ジョブの中央値 1 本ずつで、条件差 (同一ライブラリ 0.64 〜 別ドナー別施設 0.39) と guide のみの baseline が見えない。条件別や guide のみを加えた版にするか。
5. 複数 seed での再実行をするか (現状 seed 42 のみ)。

まだ直していない記述 (判断が決まれば修正する):

- `report/revision/RESULTS.md`, `report/revision/RESPONSE_DRAFT.md`, `docs/revision_summary.md`:
  - 「aggregated PCA は gPLS の約 1/13 の計算時間 (BMMC 約 6 秒 対 約 80 秒)」→ QR では成り立たない (fit 0.10 s 対 0.23 s)。
  - 「Pamona は PBMC 全数では未実行」→ 実行済み。
  - 「Pamona 0.767 対 gPLS 0.629」→ これは 3,000 核での値。全数では 0.679 対 0.610。
- `plot/Figures/paper_takeaway.md`: 第 3 項の計算コスト (v1.2.0 の 108 s / 4.25 GB、「Seurat と同程度」) と第 6 項の「guide のみ ~0.30」(実測は 0.566)。
- Fig 3A の gPLS 列、per-class F1、alluvial、confusion matrix は v1.2.0 の結果のまま。

留保:

- 旧結果を出した guidedPLS は 1.2.0 と推定 (実行ログに版の記録なし)。
- 速度測定と図用の gPLS の時間測定は、別セッションの負荷 (load 2〜5) がある状態で行った。3 回のばらつきは中央値の 3% 以下。
- 図の Pamona の時間・メモリは埋め込み計算のみ (PCA とラベル転移を含まない)、prior あり / なしの 2 本を同時実行した値。
- 図の他手法 (Seurat, Harmony, Scanorama) は計り直していない。既存の実測値。

## 出典

- 査読対応解析: `report/revision/RESULTS.md`, `docs/revision_summary.md`
- 1.3.1 での再計算と速度測定: `report/v1.3.1/summary.md`, `report/v1.3.1/REPORT_NOTES.md`, `report/v1.3.1/values_to_replace.csv`
- 図: `plot/Figures/figure_index.md`
