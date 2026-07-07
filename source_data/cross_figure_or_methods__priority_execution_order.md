# Priority execution order

Generated: 2026-07-06 07:59:05

## Recommended next phase

The next phase should be **Phase14B: Disease specificity benchmark + NIRG axis ablation**.

## Order

1. Freeze analyzable HS, AD and psoriasis datasets from the Phase13B candidate tables. This must be sample/patient-aware and platform-aware.
2. Build DSS for HS vs AD vs psoriasis using only datasets with usable expression matrices and group metadata.
3. Build ASS with random size-matched, expression-matched and inflammation-matched controls.
4. Update Figure2 and Figure3 source-data tables using DSS/ASS outputs.
5. Add failure-mode flags for platform mismatch, skin-site mismatch, low sample size and generic-inflammation dominance.
6. Only after DSS/ASS are stable, compute CTS for bulk-to-scRNA transfer.
7. Then compute STS for spatial transfer and PCS for virtual perturbation concordance.
8. Reinterpret ML output as candidate signature stability/calibration-risk, not diagnostic validation.

## Why Phase14B comes first

DSS and ASS are the identity-shifting analyses. Without them, the manuscript remains a multi-layer HS candidate-gene paper. With them, the paper can argue that it is a benchmark of disease and axis transferability with negative controls and failure modes.

## Stop rules

If AD/psoriasis matrices are not analyzable, Phase14B must report this as a failure mode instead of inventing disease specificity. If inflammation-matched controls perform as well as NIRG, the claim must be downgraded to general inflammatory transfer.
