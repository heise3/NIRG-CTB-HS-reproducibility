# Phase14B execution instruction

Generated: 2026-07-06 07:59:05

## Task name

Phase14B — Disease specificity benchmark and NIRG axis ablation for NIRG-CTB.

## Execution mode

Run formal analysis only for DSS and ASS. Do not redraw final figures until source data pass audit. Do not add drug prediction.

## Primary goal

Convert the HS NIRG manuscript from a candidate-gene pipeline into the first executable NIRG-CTB benchmark layer by computing:

1. Disease Specificity Score, DSS, for HS vs AD vs psoriasis.
2. Axis Specificity Score, ASS, for NIRG vs random, size-matched, expression-matched and inflammation-matched controls.
3. Failure Mode Score, FMS, for each dataset and control family.

## Required inputs

- Phase13B HS candidate dataset refresh table.
- Phase13B AD/psoriasis specificity-control decision matrix.
- Frozen NIRG core and extended gene sets.
- Existing bulk matrices and Phase7Q ML/ablation source data.
- Gene universe and expression background for matched controls.

## Required outputs

- `53_phase14b_DSS_ASS_benchmark/01_input_triage/disease_dataset_lock.tsv`
- `53_phase14b_DSS_ASS_benchmark/02_negative_controls/control_gene_set_manifest.tsv`
- `53_phase14b_DSS_ASS_benchmark/03_DSS/DSS_results.tsv`
- `53_phase14b_DSS_ASS_benchmark/04_ASS/ASS_results.tsv`
- `53_phase14b_DSS_ASS_benchmark/05_failure_modes/FMS_dataset_metric_flags.tsv`
- `53_phase14b_DSS_ASS_benchmark/06_figure_source_data/Figure2_CTB_source_data.tsv`
- `53_phase14b_DSS_ASS_benchmark/06_figure_source_data/Figure3_CTB_source_data.tsv`
- `53_phase14b_DSS_ASS_benchmark/07_reports/phase14b_copyable_report.md`

## Claim boundary

Phase14B can support disease/axis specificity benchmarking only. It cannot support clinical diagnostic biomarker, causal gene, therapeutic target, true perturbation or protein-localization claims.

## Stop rules

If there are insufficient analyzable AD/psoriasis processed matrices, report DSS as not executable and keep disease specificity as a limitation. If NIRG does not exceed inflammation-matched controls, report generic inflammatory transfer rather than NIRG-specific transfer.
