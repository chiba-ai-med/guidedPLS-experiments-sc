# CLAUDE.md

Claude Code がこのレポジトリで作業するときに最初に読むコンテキスト。

## このレポジトリの位置づけ

論文 1 本を **4 レポジトリの結果をマージ** して書くプロジェクトの一部。
- `chiba-ai-med/guidedPLS-experiments-sc` ← **このリポ** (single-cell マルチオミクス: scRNA + scATAC, Fig.3)
- `chiba-ai-med/guidedPLS-experiments-sim` (合成データベンチマーク, Fig.2)
- `chiba-ai-med/guidedPLS-experiments-bulk` (bulk オミクス)
- `chiba-ai-med/ImageRegistration-experiments3` (画像レジストレーション)

各レポジトリで小さく結果をまとめ、最後にマージする方針。本リポでは guided-PLS の single-cell マルチオミクス統合性能を、既存手法 (Seurat, Harmony, Scanorama) と比較する。

## 主要ドキュメントへの索引

セッション開始時に必要なら以下を読む:

- `README.md` — workflow 全体像、DAG 画像、再現コマンド
- `DATA_CONTEXT.md` — Organogenesis / Testis データセットの取得元、ファイル構成、メタデータ仕様
- `guidedPLS-context.md` — guidedPLS パッケージ (R) 本体の API リファレンス、依存関係
- `plot/Snakefile.png` — workflow の rulegraph
- `report/Snakefile.html` — Snakemake 公式 HTML レポート

## データセット

| データセット | 用途 | RNA | ATAC | ガイド条件 | 比較手法 |
|---|---|---|---|---|---|
| **PBMC** | **Main** | 10x 10k Multiome (h5) | 同上 | germlayer (broad_lineage を流用: T/B/NK/Myeloid/Other) | seurat, harmony, scanorama |
| Organogenesis | Supp | GSE186068/GSE186069 (E8.5/E9.5/E10.5) | CNP0003941 fragments | stage, germlayer, stage_germlayer | seurat, harmony, scanorama |

PBMC は同一細胞ペアなので preprocess で cell barcode に `_R` / `_A` の suffix を付けて分離保存している (Harmony merge 等が duplicate cell name で死ぬのを防ぐため)。

旧データセット (drop 済):
- **Testis**: ArchR scATAC project は barcode 形式が Signac の GAM 構築と非互換で、比較手法が走らない。説明コストが高すぎるので scope 外。生データ・出力は `data/Testis/`, `output/Testis/` にそのまま残っている (config から外しただけ)。

生データ (`data/`) と中間出力 (`output/`) は **`.gitignore` で除外**。push 不可。再生成は `snakemake -s workflow/Snakefile --cores 8 -p`。

## 実行環境

- **conda env: `snakemake`** を使うこと (`conda activate snakemake`)。Snakemake 8.10.0 + graphviz 同梱。
- `base` 環境では `conda` の dependency solver が壊滅的に遅い (1 パッケージ追加で 30 分以上固まる)。新規パッケージ追加もこの env で完結させる。
- R 側は **`r-guidedpls`** env を使う (Rscript + python3 + scanorama すべて同居)。snakemake 自体は `snakemake` env、R/Python スクリプトは `r-guidedpls` env なので、フル実行は次のように PATH を通してから:
  ```bash
  export PATH=/home/koki/anaconda3/envs/r-guidedpls/bin:$PATH
  conda activate snakemake
  snakemake -s workflow/Snakefile --cores 4 -p
  ```
  Snakefile の各ルールは `Rscript` / `python3` をそのまま呼ぶので、これを忘れると `command not found` で死ぬ。

## 現在の進捗 (2026-05-28 時点)

### 戦略 pivot
- Organogenesis (41 celltype) で gPLS は accuracy 16.4% (Seurat 47.6%) と大きく負け、UMAP でモダリティ分離が露骨。原因は (1) PLS の潜在次元が Y rank で頭打ち (9 次元 vs ベースライン 30-100 次元)、(2) RNA HVG と ATAC raw peak で feature 空間が乖離、(3) gPLS の目的関数にモダリティ結合項がない、の 3 つ。
- 改善案として interaction-Y や post-hoc Harmony を試したが、Harmony 補正は accuracy をむしろ悪化させた (-0.022)。
- **方針転換**: **細胞型数の小さい PBMC scMultiome (10x 10k, ~10 celltype) で再評価**。同じ pipeline + 同じ 3 baseline で勝負して、「celltype 数が少ない設定では gPLS が動く」ことを示す。Organogenesis は Supp に降格 (「大規模 dataset では限界」の例)。

### Organogenesis (Supp 行き)
- ✅ 4 guide condition (`stage`, `germlayer`, `stage_germlayer`; `none` は SVD 退化で削除済) + 3 baseline 評価完了
- ✅ 視覚化拡張済: gPLS UMAP、手法間 UMAP 比較、per-class F1 heatmap、alluvial flow
- 数値: gPLS_stage_germlayer 16.4% vs Seurat 47.6%

### PBMC (Main 候補)
- ✅ 10x 10k Multiome データダウンロード `data/PBMC/` (~2.7GB)
- ✅ `src/preprocess_pbmc.R` + `workflow/preprocess_pbmc.smk` 作成
- 🔄 preprocess 実行中 / 完了次第 gPLS + baseline 走らせる

### Testis (drop)
- 比較手法非互換のため scope 外。生データ/出力は `data/Testis/`, `output/Testis/` に残置。

## 査読対応の追加解析 (BIOINF-2026-2613, 2026-12-08)

- `workflow/revision.smk` (target `revision`、デフォルトの `all` には含まれない)。出力は `output/revision/` と `report/revision/` のみで、既存の main 結果・図は上書きしない。
- 実行: `snakemake -s workflow/Snakefile --cores 16 --resources scanorama=1 pamona=3 -p revision` (`scanorama=1` 必須)。
- 追加 Python 依存 (Pamona / POT / anndata) は `envs/revision-venv` (r-guidedpls の python から `venv --system-site-packages`、`envs/revision-requirements.txt`)。
- 追加データ: BMMC multiome GSE194122 (`data/BMMC/`, データセット全体は 10 donor / 4 site / 13 batch。解析に使うのは 4,000 核以上の 11 batch = **8 donor** / 4 site)。PBMC は単一ドナー・同一核なので donor-level 評価は BMMC で実施。`.h5ad.gz` のみ残してあり、`rev_bmmc_extract` を再実行する場合は `gunzip -k` が必要。
- **論文改訂用のまとめは `docs/revision_summary.md`** (2026-12-09 最終確認: 予定した実験は全完了、dry-run で未実行ジョブなし)。
- 設計は `report/revision/DESIGN.md`、結果は `report/revision/RESULTS.md`。パラメータと seed は `config/config.yaml` の `revision:`。
- guidedPLS パッケージの定義は変更していない。class-size 正規化などの変法は `src/rev_linear_methods.R` 内の再実装 (`gpls_classmean` / `gpls_classsqrt`)。

### 査読対応の現状メモ (2026-12-09 時点)

- 解析 A〜D は完了・push 済 (commit `4e85d06`、Metadata-aggregated PCA 追加は後続 commit)。内部目標 2026-12-17、再投稿予定 2027-01-13。
- 主な結果 (詳細は `report/revision/RESULTS.md`):
  - PBMC は単一ドナー・同一核。guide のみの多数決 baseline が 0.566、gPLS 0.614 (null 成分を除くと 0.644)、Pamona (guide prior, 3,000 細胞) 0.767 [12/22: 全 10,000 核では 0.679]、Seurat 0.867。
  - BMMC: 同一ライブラリ内では gPLS 0.65 で guide のみ (0.62) をわずかに上回るが、別ライブラリ (別施設 / 別ドナー) では 0.40〜0.48 に落ち、guide のみ (0.49〜0.56) を下回る。Seurat は全条件で上。
  - `guidedPLS()` は I クラスに対し I 成分を返すが rank は I−1 (最後の成分は任意方向)。class sum 集約のため大クラスが支配的。
- 比較方針の変更 (2026-12-09, sim での追加実験を受けて): guided-CCA は比較対象から除外 (既存の `gcca` 結果とコードは保存、追加作業はしない)。`gcca` は `workflow/revision.smk` のどの手法リストにも入っておらず (`ARCHIVED`)、`revision` / `revision_runs` では実行されない。12/8 実行分は `output/revision/runs/*/*/gcca*` にそのまま残し、数値は `report/revision/tables/archive/gcca_*.csv` に内部記録として分離 (比較表・図には含めない)。12/9 の再実行では gcca は走っていない (出力・ログとも 12/8 のまま)。`gcca` を手法リストに戻さないこと。Multi-block PLS は実施しない。**Metadata-aggregated PCA (`aggpca`, `aggpca_ls`) を追加** — sim の `fit_aggpca()` と同じ定式化 (数値一致を確認)。
  - 後処理を揃えた 2×2 (生スコア / モダリティ別 z-score) も実施 (`gpls_raw`, `aggpca_ls_z`)。どちらの後処理でも aggpca_ls ≥ gPLS。z-score なしの gPLS は全条件で guide のみを下回る。
  - Response to Reviewers の英語案と内部メモ: `report/revision/RESPONSE_DRAFT.md`。
  - 結果: PBMC では gPLS と同等 (aggpca_ls 0.633 vs gpls_rank 0.644、逆方向・balanced accuracy・FOSCTTM は aggpca が上)。BMMC の別ライブラリ条件では aggpca_ls が gPLS より +0.10〜0.12 高く、guide のみと同等以上。計算時間は BMMC で約 1/13 (約 6 秒 対 約 80 秒 / シナリオ) — これは 1.2.0 の SVD ソルバーでの値。1.3.1 の QR では両者とも約 2 秒で差はない。PBMC の時間は並列負荷下の記録値で目安のみ。
- 残作業 (解析ではなく判断・執筆):
  - 本文 / Response の主張の調整 (支持されるのは「feature link 不要」まで。「高精度」は不可、Metadata-aggregated PCA が同等以上かつ軽量である点への立場表明が必要)。
  - `plot/Figures/paper_takeaway.md` 第 6 項の「guide のみ ~0.30」は 0.566 と合わない → 2026-12-22 修正済み。
  - null 成分を除く扱い (`gpls_rank`) を本文に採用するかの判断。
  - Zenodo DOI、図の alt-text。
  - 必要なら複数 seed での再実行 (現状 seed 42 のみ、約 1.5 時間 / seed)。
- 未コミットのまま残してあるもの (査読対応とは無関係、触っていない): `plot/Figures/supplementary/PBMC/SuppFigS3〜S5` の変更、`src/fix_pbmc_gpls_titles.R`。

## guidedPLS 1.3.1 での差分再計算 (2026-12-22)

- `workflow/v131.smk` (target `v131_runs`, `v131`)。コンテナ `ghcr.io/rikenbit/guidedpls:e6c1678` を `--use-singularity` で使用。出力は `output/v1.3.1/` と `report/v1.3.1/` のみ、旧結果 (`output/revision/`, `report/revision/`) は不変。
- まとめは `report/v1.3.1/summary.md`、**報告事項と判断待ちの点は `report/v1.3.1/REPORT_NOTES.md`**。全成分を使う `gpls` / `gpls_gam` / 通常解析は null 成分の任意方向のため値が変わる (PBMC gpls 0.6141 → 0.6095)。`gpls_rank` と aggregated PCA は不変。
- 旧結果の guidedPLS は 1.2.0 (ログに記録なし、推定)。
- QR の実測: fit 関数 PBMC 27 倍 / BMMC 117 倍。上の「aggpca は計算時間 約 1/13」は QR では成り立たない (2026-12-22 に各文書へ注記済み)。

## 最終図表: Fig. 4・S6・S7 (2026-12-22)

- 図番号: **PBMC = Fig. 4、Organogenesis = Fig. S6、BMMC = Fig. S7** (旧 `Fig3*` ファイルは現 Fig. 4 に相当)。まとめは **`docs/final_revision_v131.md`**、図の一覧は `plot/Figures/figure_index.md` 冒頭。
- guided-PLS は有効成分のみ (d_i/d_1 > 1e-8。PBMC 5 中 4、Organogenesis stage 3 中 2)。採用値: PBMC 0.6439、Organogenesis germ-layer 0.4168 (12/22 に胚葉の対応表を固定して再採点。旧採点 0.2668 は使わない。下の「Fig. S6 の胚葉再採点」参照)、BMMC 条件別平均 0.649 / 0.650 / 0.478 / 0.479 / 0.397。全成分の値 (0.610〜0.616、0.280) と 70 件中央値 0.515 は使わない。
- コード: `src/final_rank_utils.R`、`src/final_gpls_rank.R`、`src/final_tables.py`、`src/final_figures.R`、`workflow/final_timing.sh`、テスト `tests/`。出力は `output/final_v131/`、表は `report/final_v131/tables/`。Snakemake には未組み込み (直接実行)。
- 時間・メモリは測定範囲が揃っていない (gPLS は 3 回中央値、比較手法は 6/1 の 1 回、Pamona は埋め込みのみ)。速度の順位や倍率は書かない。

## Fig. S6 の胚葉再採点と査読回答の整合 (2026-12-22, commit `99925f5` の後)

- RNA 側の germ layer は配布メタデータではなく cell type から作る。対応表は **`config/organogenesis_celltype_germ_layer.tsv`** (版 1、ハッシュは `.version.json`、出典は RNA atlas 著者の `tome_code` の群分け)。Python は `src/org_germ_layer.py`、R は `src/org_germ_layer.R` で同じ表を読む。表を書き換えたら版とハッシュも更新すること。予測成績を見て割当を変えない。
- 新しい値 (分母 9,977): gPLS 0.4168、Seurat 0.8621、Harmony 0.7292、Scanorama 0.7037。gPLS は 4 手法中最下位で、stage ごとの RNA の最頻胚葉 (3 時点とも Mesoderm) を割り当てた 0.650 も下回る。旧採点の対応は `report/final_v131/tables/figS6_old_mapping/figS6_celltype_to_germ_layer_map.csv` で定義し、`rna_metadata.csv` の `germ_layer` 列は採点に使わない。未確定は Neuromesodermal progenitors と Primordial germ cells の 2 型。
- 再採点: `python3 src/final_tables.py s6`、図: `Rscript src/final_figures.R figS6_scoring`。旧い表は `report/final_v131/tables/figS6_old_mapping/`。
- `output/Organogenesis/preprocess/rna_metadata.csv` の `germ_layer` 列は旧辞書のまま (前処理は再実行していない)。採点と図はこの列を使わない。
- PBMC のクラスサイズ補正 (有効成分 4 列) と回答書用の参照表: `src/pbmc_reference_tables.py`。`report/revision/RESPONSE_DRAFT.md` Part 1 は 12/22 に書き直し済み。詳細は `docs/final_revision_v131.md` §10。

## Fig. S6 は 5 手法 (2026-12-24, `paper-r1` より後)

- Pamona (発生ステージを prior、RNA 10,000 + ATAC 9,977 の全細胞) を第 5 手法として追加。胚葉精度 0.441 (4,398 / 9,977、予測 Unknown 578)、埋め込み工程のみで 1,146 秒・19.7 GB (1 回、4 スレッド)。gPLS 0.417 は 5 手法中最下位のまま。Pamona も stage の最頻胚葉 0.650 を下回る。
- S6a の gPLS 列は UMAP ではなく、標準化した有効 2 成分の直接散布図 (正式版)。右 4 列は cosine UMAP。`src/final_figures.R` の `figS6` / `figS6_scoring` / `figS6_stage_legend` はどれも 5 列で描く。
- 実行は `bash workflow/figS6_pamona.sh` (再開可能、Snakemake 未組み込み) → `python3 src/final_tables.py s6` → `Rscript src/final_figures.R figS6`。詳細と再現手順は `docs/final_revision_v131.md` §13、原稿の差し替え案は `report/final_v131/figS6_pamona_manuscript_notes.md`。
- この結果は Zenodo にアーカイブ済みの `paper-r1` (commit `0bdcf01`) には含まれない。タグ・Release・DOI は変更しないこと。

## 論文上の位置づけ (2026-12-22, 著者確認)

- 改訂中の原稿では **Metadata-aggregated PCA (`aggrPCA`) も提案手法側として扱う** (guidedPLS パッケージ 1.3.1 に収録)。したがって「aggregated PCA が gPLS と同等以上」は競合に負けたという話ではなく、提案手法群の中の比較。上の「立場表明が必要」というメモはこの方針で解消。
- 残る論点は guide のみの baseline との差 (別ライブラリ条件では全成分 gPLS が下回る。aggpca_ls は同等以上)。

## 開発上の注意

- 論文用に厳選した図は `plot/Figures/` に手動でコピーする予定 (まだ空)。`output/**/figures/` の自動生成図と区別する。
- `workflow/dag.sh` と `workflow/report.sh` で DAG 画像と HTML レポートを再生成できる。
- Snakefile は単一エントリ。`.smk` は `include:` 経由なので個別実行は不可。
