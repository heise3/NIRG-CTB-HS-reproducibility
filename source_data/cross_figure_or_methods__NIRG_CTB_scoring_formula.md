# NIRG-CTB scoring formula draft

Generated: 2026-07-06 07:59:05

This file defines formulas for the next execution phase. The formulas are not results. They are a frozen scoring proposal to prevent post hoc claim inflation.

## Notation

- `g` denotes a gene or gene set.
- `c` denotes a cohort or dataset.
- `d` denotes disease context: HS, atopic dermatitis or psoriasis.
- `k` denotes a candidate cell type or cell population.
- `s` denotes a spatial spot, region or AOI.
- `M` denotes a module, such as NIRG core, NIRG extended, bulk candidate module, pathway module or virtual perturbation DRG module.
- `Z(.)` denotes within-comparison standardization.
- `Control_j` denotes the j-th random, size-matched, expression-matched, candidate-background or inflammation-matched control gene set.

## 1. Disease Specificity Score, DSS

`delta_d,c = effect_size(NIRG score in disease d vs matched control within cohort c)`

`DSS_c = Z(delta_HS,c) - max[Z(delta_AD,c), Z(delta_PSO,c)]`

`DSS_meta = weighted_mean(DSS_c, weight = patient_or_sample_level_precision)`

Interpretation: positive DSS supports HS-enriched signal relative to AD/psoriasis controls. It cannot be interpreted as diagnostic performance or HS-specific biology unless external validation and control matching are strong.

## 2. Axis Specificity Score, ASS

`ASS_c = (Score_NIRG,c - mean(Score_Control_j,c)) / sd(Score_Control_j,c)`

Report separate ASS values for random size-matched, expression-matched, candidate-background and inflammation-matched controls. If NIRG does not exceed inflammation-matched controls, the result must be described as general inflammatory signal rather than NIRG-specific signal.

## 3. Cell-context Transfer Score, CTS

`CTS_k = weighted_mean(RankConcordance_bulk_to_cell(k), ModuleEnrichment_k, DetectionQuality_k, PatientSupport_k)`

The score must be penalized when evidence is cell-count-heavy but patient/sample-light. The claim is candidate cell-context transfer, not a pathogenic cell-state conclusion.

## 4. Spatial Transfer Score, STS

`STS = mean(SpatialCorrelation(M, region), RegionEnrichment(M), DeconvolutionConcordance(celltype, M)) - ExpectedPermutationScore`

Permutation or shuffled-region controls should be used where spatial coordinates permit it. AOI-level data should be reported separately from spot-level Visium-style data.

## 5. Perturbation Concordance Score, PCS

`PCS = SignedEnrichment(DRG_virtualKO, M_bulk_or_spatial) + Jaccard(DRG_virtualKO, M) + PathwayRankConcordance(DRG_virtualKO, pathway)`

PCS is a computational concordance score. It cannot be described as a real knockout, overexpression, or causal perturbation effect.

## 6. Genetic Association Support Score, GASS

`GASS_gene = capped[-log10(FDR_gene)] * DirectionConsistency * DataAvailabilityWeight`

If only lead SNP, GWAS Catalog or weak TWAS signals are available, GASS must be downgraded. Without colocalization/fine-mapping and independent genetic replication, GASS is association support only.

## 7. Failure Mode Score, FMS

`FMS = sum_i(weight_i * failure_flag_i)`

Candidate flags include low scRNA detection, generic inflammation dominance, platform dependency, unstable threshold, small patient/sample n, tissue-site mismatch, uncertain metadata, weak GWAS availability, and spatial-resolution mismatch. FMS is reported next to DSS/ASS/CTS/STS/PCS/GASS to make negative results visible.
