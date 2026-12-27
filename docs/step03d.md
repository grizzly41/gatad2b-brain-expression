# STEP03D — Velmeshev 2023 UCSC count extraction
DOI: 10.1126/science.adf0834. Primary: UCSC Cell Browser All Cells / snRNA-seq.
CELLxGENE dataset version 44aa77ee-b420-4aaf-9d8c-4874b558faa7 (17,631 features) was excluded for target quantification because both var and raw/var lacked GATAD2B. UCSC source has 20,116 symbols and GATAD2B at row 1210 (one-based); Ensembl identity is external, not encoded in its symbol-only list. Gene activity data are not RNA counts.

Local source hashes are pinned in config/velmeshev_ucsc.json, not upstream checksums. The parent manifest and local raw data must exist; adjust manifest path explicitly if relocated. Full matrix scan checks integer encoding, dimensions, bounds, counts, overflow, and coordinate uniqueness using a packed bitmap (about 1.8 GB for real data). No downsampling or dense expression matrix. Zero-total nuclei are retained. Missing optional panel genes are reported, not filled with zero. Metadata inconsistencies are reported for scientific review rather than silently corrected.

Run in the local conda environment gatad2b-sc (Python 3.12, NumPy):
```sh
python -m unittest discover -s tests -v
python -u scripts/step03d_ucsc.py
```
Cell-level output, data and logs remain local. Only code, config, docs and synthetic tests belong in git. Evidence zip contains aggregate summary and source config, not per-cell data. Do not interpret pooled detection as independent donor evidence; donor-aware analyses follow after metadata review.
