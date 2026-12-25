# GATAD2B brain expression atlas — STEP00/01R1

研究目的：正常ヒト・マウス脳の領域、発生段階、細胞種における GATAD2B/Gatad2b の発現を体系化し、GAND変異の機能研究と既存構造解析に接続する。正常発現と変異影響を区別する。独立研究として既存資産を変更しない。

## 実行（macOS / zsh）
新規ディレクトリとして展開する。既存ディレクトリがある場合は上書きしない。
```zsh
cd ~/project/gatad2b-brain-expression
mamba env create -f environment.yml
conda activate gatad2b-brain
python -m unittest discover -s tests -v
python scripts/step01_regions.py --download
```
既存同名環境があれば新規作成せず内容を確認。curlで取得が失敗したときは公式ページから3ファイルを data/raw/hpa/ に保存し、--download なしで実行。STEP01R1では2026-12-25に検証したZIPのSHA256を設定ファイルに固定し、異なる入力では停止する。配布元の更新時は別途確認して設定を改訂する。

STEP01は各データセットのnTPMを抽出し、独立の横棒図（PDF/PNG）、TSV、実行記録、evidence.zipをタイムスタンプ付きで出力。領域数が変わった場合や欠損・重複・非有限値は停止。既存入力を上書きしない。GTExとHPAの値を直接統合しない。

### 研究工程
- [x] STEP00 プロジェクト設計・データ源登録・初期コード・合成回帰試験
- [x] STEP01 正常脳の領域別RNA発現（ヒトHPA/GTEx・マウスHPA）
- [x] STEP02 BrainSpan発生時系列（年齢・領域・ドナー単位）
- [ ] STEP03 正常脳の細胞種・空間発現（独立アトラス、発現陽性率・ドナー単位pseudobulk）
- [ ] STEP04 GSE244477胎生E16.5野生型対Gatad2b変異マウス（個体/ライブラリ同定後、擬似反復回避）
- [ ] STEP05 GATAD2A/Gatad2a・NuRD関連遺伝子の比較、相関・多重検定
- [ ] STEP06 変異体構造・機能の統合、論文化図表・再現性

STEP03以降は設計のみ。STEP01/02は検証環境で実データ解析済み。合成試験の値は生物学的結果ではない。RNA量とタンパク質量は別の測定であり、発現量は病因や因果関係を直接証明しない。

## STEP01R1: mouse archive identifier correction

HPAのマウス脳領域別ファイルは、実際のZIPではヒトEnsemblのオルソログキーで索引されていた。マウスの生物学的IDは `ENSMUSG00000042390`、配布元検索キーは `ENSG00000143614`。双方と元の遺伝子名を出力する。ID／遺伝子名の一致、SHA-256、領域数、重複、値の有限性を検証する。自動フォールバックや欠損補完はしない。

## Git / GitHub
Git管理対象はコード、設定、テスト、ドキュメント、CIのみ。生データ・計算結果・ログ・認証情報は管理対象外。GitHub Actionsは合成データによる回帰試験のみを実行し、実データの合格と区別する。
データは各配布元の規約に従う。HPAの利用条件はCC BY 4.0と第三者条件を含む（[HPA licence](https://www.proteinatlas.org/about/licence)）。コードの公開ライセンスは著作権者が選択するまで未設定。

## STEP02 — BrainSpan developmental expression

Use the existing gatad2b-brain environment (no new dependencies).
```zsh
python -m unittest discover -s tests -v
python scripts/step02_brainspan.py --download
```
The official Gencode v10 gene-level RNA-seq ZIP is pinned by SHA-256;
do not replace it with a v3c or exon dataset. The full matrix is streamed,
all row indexes and widths are validated, and the target row is confirmed
against Ensembl, symbol and Entrez ID. Each sample remains linked to
its donor, exact age and original structure. Analyses collapse any multiple
samples from one donor-region by median, retain all 26 structures without
automatic merging, and compare regions separately. Stage bins are
analytical categories, not official developmental periods. No interpolation,
missing-value imputation or cross-dataset RPKM/nTPM comparison.

Outputs: sample/donor-region TSV, exact age and stage summaries, prenatal vs
postnatal descriptive contrasts (minimum 3 donors per group), paired
leave-one-donor-per-group sensitivity (not confidence intervals), four
PDF/PNG figures, and evidence ZIP. All results are private by default.

### STEP02E2 — exploratory donor-level statistical evaluation

After generating a complete STEP02 result, pass its exact directory:
```zsh
python scripts/step02e2_statistics.py --parent results/step02/<run_id>
```
The script verifies the parent archive, source and output hashes, then independently
rechecks deletion sensitivity. Within each eligible region (>=3 donors per period),
it estimates postnatal minus prenatal median RPKM and marginal 95% percentile
bootstrap intervals, tests rank distributions using two-sided permutation
(exact if <=100,000 assignments; otherwise 50,000 seeded draws), and adjusts the
regional family using Holm. Age-restricted and sex-stratified summaries are
descriptive only. No cross-region independence or causal relationship is assumed.
Observational confounding and sparse strata remain limitations. All output files
are private by default; no data or results are committed.
