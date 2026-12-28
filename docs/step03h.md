# STEP03H / STEP03J2 — Zhu developmental human brain analysis

## Sources

- Zhu et al. (2023), DOI: 10.1126/sciadv.adg3754
- GEO: GSE204683
- Zenodo: 7703253
- CELLxGENE dataset version: 6de7295c-997f-4658-8e34-ce705b4470c4
- Source identifiers and checksums: `config/zhu2023.json`

## Scope

The analysis covers 45,549 nuclei, 12 donors and 13 NuRD-related genes.

GEO and CELLxGENE represent the same nuclei and are not
independent biological replication cohorts.

## Replay workflow

The STEP03J2 scripts are independently implemented replay
and verification programs for the frozen STEP03H analysis.

Validated environment:

- macOS arm64
- Python 3.12.16
- anndata 0.13.5
- numpy 2.5.5
- pandas 3.1.2
- h5py 3.16.0
- R 4.6.1, Matrix 1.7.5

Example commands, executed from the repository root:

    conda activate gatad2b-sc

    python scripts/step03j2a_zhu_replay.py \
        --root "$PWD" \
        --rscript /opt/homebrew/bin/Rscript

    python scripts/step03j2b_zhu_aggregation.py \
        --root "$PWD"

    python scripts/step03j2c_zhu_verify.py \
        --root "$PWD"

    python -m unittest discover -s tests -v

The historical replay scripts retain checksum-pinned paths
to existing data and result directories, including dated
parent directories.

A fresh run creates a new timestamped result directory.
Subsequent stages require the corresponding parent paths
and hashes to be explicitly updated and verified.

These commands are not a standalone download-to-result
workflow for a clean repository clone. Raw datasets,
derived matrices and frozen historical results are not
distributed in Git.

## Verification

- GEO sparse matrix: 30,201 features, 45,549 nuclei.
- GEO numerical QC: 85,986,944 stored entries.
- Exact GEO-to-CELLxGENE cell, donor and author cell type IDs.
- Exact reconciliation of all 13 panel genes in raw/X.
- X agrees with log1p(raw/X) across 85,516,976 entries.
- Fine donor-cell-type aggregation: 2,106 rows.
- Broad neuronal aggregation: 312 rows.
- Descriptive contrasts: 2,730 rows.
- Primary GATAD2B contrasts: 11 rows.
- Deletion scenarios across contrast rows: 37,674.
- Maximum contrast numerical discrepancy: 5.684342e-14.
- Project regression tests: 62 passed.

## Principal descriptive findings

At the minimum of 50 nuclei per donor-cell group:

| Group | Prenatal donors | Postnatal donors | Postnatal minus prenatal CPM |
|---|---:|---:|---:|
| ALL | 4 | 8 | -18.445462 |
| EN_combined | 4 | 6 | -5.116057 |
| IN_combined | 4 | 7 | -69.582257 |

The inhibitory neuronal result retains a negative direction
under all tested donor-deletion perturbations at minimum
nucleus thresholds of 10, 30, 50 and 100.

Detection fraction does not demonstrate a corresponding
robust negative change in this group.

## Scientific limitations

- Distributed expression counts are integer-valued, but
  their status as original uncorrected UMIs is not established.
- The GEO and CELLxGENE matrix library sums are different.
- Prenatal and postnatal tissues differ.
- Developmental groups contain only two donors per stage.
- Broad neuronal groups are analyst-defined.
- Subtype composition can differ across developmental stages.
- Source age definitions differ between portals.
- Independent age metadata extraction was not covered by
  the STEP03J2 numerical replay.
- Cross-study donor independence has not been established.
- Donor-deletion ranges are not confidence intervals.
- No statistical inference or causal inference is claimed.
