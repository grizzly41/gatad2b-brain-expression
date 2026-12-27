# STEP03I — Wang et al. developmental neocortex

## Data source

Wang et al., Nature (2025).
DOI: 10.1038/s41586-024-08351-7.

The pinned CELLxGENE H5AD contains 232,328 nuclei,
27 donors and 38 biological samples.

See `config/wang2025.json` for the versioned asset
and source checksums.

## Analysis workflow

- STEP03I1B: H5AD acquisition and structural inspection.
- STEP03I2: integer-count validation and panel extraction.
- STEP03I3: donor-region-cell-type pseudobulk aggregation.
- STEP03I4: exploratory effect sizes, bootstrap intervals,
  donor deletion sensitivity, paralog ratios, and paired
  regional comparisons.
- STEP03I5: output verification, figures and freeze manifest.

The scripts preserve the historical analysis implementation.
The dated parent directories and hashes in the scripts refer
to the validated local runs.

They are not yet a fully path-independent end-to-end workflow.
A new execution produces new result directories and may
require explicit parent-path configuration.

## Official result directories

- STEP03I1B: 20261227T113341138033Z
- STEP03I2: 20261227T122841580992Z
- STEP03I3: 20261227T125808649698Z
- STEP03I4: 20261227T130227153301Z
- STEP03I5: 20261227T130552236522Z

## Scientific results

The distributed raw/X matrix passed numerical validation
for 624,429,393 stored entries.

GATAD2B was detected in 109,985 nuclei (47.34%).

Within PFC and V1, prenatal-to-infant expression differences
were negative for all-cell, glutamatergic and GABAergic
groups across four nucleus-count thresholds and three
expression-quantity metrics.

GATAD2B/GATAD2A expression ratios decreased in GABAergic
groups and increased in glutamatergic groups in both regions.

These results are exploratory.

## Limitations

- Distributed integer counts are not definitively certified
  as original uncorrected UMI counts.
- Donor ID family and developmental stage are confounded.
- Donor ID family is not a certified experimental batch.
- Cell-type composition and maturation may differ by age.
- Cross-study donor independence is not established.
- Bootstrap intervals are marginal descriptive intervals.
- GATAD2B nominal postnatal and paired-region comparisons
  did not reach significance after Holm correction.
- Transcript abundance does not establish protein abundance,
  NuRD composition, or functional paralog compensation.

## Regression tests

Run:

    python -m unittest discover -s tests -v

The existing STEP03I4 tests cover core statistical
calculations and the confounding guard. The extraction and
aggregation workflows were validated on the pinned real
dataset; complete synthetic end-to-end test coverage
remains to be implemented.

## Data management

Raw single-nucleus matrices, cell-level outputs, results,
and logs are excluded from the public Git repository.

Use the primary data source to obtain the input dataset.
