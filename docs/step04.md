# STEP04: Cross-atlas developmental expression analysis

## Scope

Cross-study integration of GATAD2B developmental expression
using BrainSpan and three single-nucleus RNA resources:
Velmeshev, Zhu and Wang.

The single-nucleus datasets contain 987,249 nuclei and
145 donor records in total. Cross-study donor independence
has not been established.

## Workflow

- STEP04A2: cross-atlas developmental expression contrasts
- STEP04B1: paired excitatory/inhibitory neuronal contrasts
- STEP04C1: 13-gene NuRD-related expression panel
- STEP04C2: GATAD2B/GATAD2A log-ratio decomposition
- STEP04D1: threshold, source and common-donor sensitivity
- STEP04E: checksum-pinned descriptive result freeze

## Principal observations

### Developmental GATAD2B expression

All six primary comparisons across four atlas resources
showed lower infant expression than fetal expression.

The observed within-cohort decreases ranged from
27.4% to 60.1%.

All six directions were stable under the specified
donor-deletion sensitivity analysis.

### Neuronal GATAD2B expression

Paired inhibitory/excitatory GATAD2B expression comparisons
showed stronger relative decreases in inhibitory neurons
in the Wang PFC and V1 subsets.

This observation was not consistently reproduced in the
Velmeshev primary subset. The Zhu primary paired analysis
was held because of inadequate infant donor coverage.

### GATAD2B/GATAD2A expression ratio

The GATAD2B/GATAD2A expression ratio increased in all three
eligible excitatory-neuron primary conditions and decreased
in all four eligible inhibitory-neuron primary conditions.

Paired neuronal contrasts were directionally stable across
all tested nucleus thresholds in the three eligible primary
conditions.

Mathematical decomposition identified a large contribution
from differences in GATAD2A developmental expression.

### Sensitivity analyses

The paired GATAD2B/GATAD2A result was directionally
consistent in the Velmeshev and Herring source subsets.

The Wang result remained negative when restricted to
donors represented in both PFC and V1.

## Scientific interpretation

The results support developmental and neuronal group-dependent
differences in GATAD2A and GATAD2B transcript abundance.

Expression ratios must not be interpreted as protein
stoichiometry, biochemical NuRD complex assembly, or
evidence of causal developmental regulation.

## Limitations

- Observational, cross-sectional data.
- Approximate harmonization of developmental stages.
- Nonidentical anatomical sampling.
- Potential source-stage confounding.
- Within-group neuronal subtype composition differences.
- Small donor counts in several strata.
- Uncertified cross-study donor independence.
- Different expression count processing across sources.
- No pooled cross-study effect estimate.
- No confirmatory statistical inference.

Coverage holds are preserved and are not replaced with
imputed values or treated as null effects.

## Reproducibility

See config/step04_integration.json for historical run
identifiers, source script hashes and result anchors.

The STEP04 scripts consume existing checksum-pinned
donor-level and aggregate outputs. They do not implement
a standalone raw-data-to-result workflow for a fresh clone.

Raw data, donor tables, logs and result archives are not
distributed through Git.

All 68 project regression tests passed in the validated
macOS arm64 environment.
