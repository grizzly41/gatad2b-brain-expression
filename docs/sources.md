# 出典登録（2026-12-25）
- HPA brain data: https://www.proteinatlas.org/humanproteome/brain/data — 公開説明はv26.0, Ensembl 109。human HPA 11領域 / GTEx 10領域 / mouse HPA 12領域。設定ファイルは公式配布ファイル名に対応。単位、領域集計、配布バージョンを各々保持。
- Human GATAD2B: https://www.proteinatlas.org/ENSG00000143614-GATAD2B/brain
- Mouse Gatad2b: https://www.ncbi.nlm.nih.gov/gene/229542 — ENSMUSG00000042390、MGI:2443225。
- BrainSpan: https://www.brainspan.org/static/download.html — gene-level RNA-Seq Gencode v10; RPKM、列メタデータ、ドナー単位。
- GSE244477: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE244477 — E16.5脳皮質。ライブラリ/個体情報は実データに照合してから解析。
- https://doi.org/10.1038/s41398-023-02678-x — 既報の発生時系列とGatad2b変異マウス。先行知見の再現と独立検証を明確に分離。
- Allen Brain Atlas: https://brain-map.org/ — STEP03候補。具体的アトラス・版・ライセンス・取得手順は次工程で凍結。

## 統計と再現性
領域別集計は記述統計。個人レベルの分散や有意差はサンプル単位データ取得後に評価する。種間の値は組織対応・測定・正規化の違いを明記し、絶対値比較しない。欠損をゼロとしない。発生年齢・細胞クラスタ・個体情報を保全し、同一ドナーの反復測定を独立サンプル扱いしない。DEは対応する生物学的反復と設計が成立する場合のみ実施する。

## STEP01R1 実ファイル検証（2026-12-25）
- マウス領域ZIPの `Gene` 列は200,148行すべてがヒトEnsembl ID形式。対象キー `ENSG00000143614`、`Gene name=GATAD2B` の12行を確認。
- 生物学的マウスID `ENSMUSG00000042390` は上記のNCBI Gene（229542）とMGI:2443225に対応。元アーカイブにマウス固有IDが直接記録されているとは主張しない。
- 設定で両IDを区別し、全3ZIPのSHA-256を固定。HPA公式説明: https://www.proteinatlas.org/humanproteome/brain/data
- HPA利用条件: https://www.proteinatlas.org/about/licence — GTEx等の第三者条件にも留意し、ZIPや派生結果の公開は別途確認する。

## STEP02 BrainSpan snapshot
- Official source: https://www.brainspan.org/static/download.html
- Gencode v10 gene-level RNA-seq: https://www.brainspan.org/api/v2/well_known_file_download/267666525
- Archive readme confirms gene-level RPKM. 52,376 gene rows × 524 tissue samples;
  42 donors, 26 original structures, 31 reported ages. First expression matrix
  column is a 1-based row number, not an expression value. Metadata order
  and index are checked. GATAD2B row 8523, internal gene_id 36732,
  ENSG00000143614, Entrez 57459.
- Data terms: https://alleninstitute.org/legal/terms-of-use/ ; review source
  permissions and citations before redistributing data or derivative outputs.
