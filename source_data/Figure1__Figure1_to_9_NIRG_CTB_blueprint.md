# Figure 1-9 NIRG-CTB blueprint

Generated: 2026-07-06 07:59:05

This blueprint rebuilds the existing nine-figure system around benchmark questions rather than candidate-gene accumulation. It does not add new biological conclusions.

## Figure 1. NIRG-CTB framework and data resource map

Scientific question: What benchmark tasks, datasets and evidence layers define NIRG-CTB?

Source data: Phase51 phase/figure matrices, data_summary_counts, frozen NIRG sets, protocol reference audit, Phase13B dataset refresh

Old panels reused: overview/resource elements and finalHD figure manifest only

New panels required: CTB task diagram; dataset-layer map; seven-metric dashboard; claim-boundary/failure-mode map

Exact benchmark/metric: FMS overview plus DSS/ASS/CTS/STS/PCS/GASS task definitions

Claim boundary: framework/resource definition; no biological result

Q2 positioning support: YES if source data and code are transparent

Main risk: could look conceptual unless linked to executable metrics and datasets

Decision: REBUILD_REQUIRED


## Figure 2. NIRG axis specificity and negative-control benchmark

Scientific question: Does the frozen NIRG axis exceed random, expression-matched and inflammation-matched controls?

Source data: frozen NIRG core/extended sets, Phase7Q ablation controls, bulk feature pool

Old panels reused: old Figure4 axis audit; parts of Figure2 feature-pool evidence

New panels required: control-family design; ASS distributions; inflation/failure flags

Exact benchmark/metric: ASS

Claim boundary: axis specificity benchmark only; no unique mechanism proof

Q2 positioning support: YES, central benchmark panel

Main risk: inflammation-matched controls may reduce NIRG uniqueness

Decision: PHASE14B_PRIORITY


## Figure 3. Disease-specificity benchmark across HS, AD and psoriasis

Scientific question: Is NIRG signal more compatible with HS than AD/psoriasis controls?

Source data: Phase13B HS and AD/psoriasis candidate tables; analyzable processed matrices after triage

Old panels reused: none directly, except current bulk/NIRG definitions

New panels required: disease cohort map; per-disease effect matrix; DSS meta-score; failure flags

Exact benchmark/metric: DSS

Claim boundary: disease-specificity benchmark; AD/psoriasis are controls, not HS validation cohorts

Q2 positioning support: YES if enough processed disease-control matrices pass triage

Main risk: heterogeneous disease datasets and skin-site/platform mismatch

Decision: PHASE14B_PRIORITY


## Figure 4. Bulk-to-cell context transfer benchmark

Scientific question: Which candidate cell populations carry the tissue-level NIRG signal?

Source data: bulk candidate NIRGs, scRNA annotations, NIRG activity and detection tables

Old panels reused: old Figure1 scRNA atlas; old Figure2 candidate pool

New panels required: bulk-to-cell transfer matrix; patient/sample-aware confidence; low-detection penalties

Exact benchmark/metric: CTS

Claim boundary: candidate cell-context transfer; not pathogenic/key cell proof

Q2 positioning support: YES if patient/sample-aware

Main risk: cell number inflation and annotation inconsistency

Decision: REANALYZE_AFTER_PHASE14B


## Figure 5. Candidate signature stability and calibration-risk benchmark

Scientific question: How stable is the candidate signature under dataset, threshold and control stress tests?

Source data: Phase7Q repeated nested CV, label permutation, LODO, threshold stability and ablation source data

Old panels reused: old Figure3 and Phase7Q source data

New panels required: stability map; calibration-risk map; ANN demotion note if used

Exact benchmark/metric: model stability plus FMS; optional ASS overlay

Claim boundary: candidate signature audit; no clinical diagnostic biomarker

Q2 positioning support: CONDITIONAL; useful if presented as benchmark not diagnosis

Main risk: high AUC with threshold failures can be misunderstood or attacked

Decision: REINTERPRET_REQUIRED


## Figure 6. Gene-context importance and regulatory neighborhood benchmark

Scientific question: Which candidate genes retain support across source evidence, regulatory/pathway neighborhood and genetic association layers?

Source data: frozen NIRG evidence tables, TWAS/GWAS association summaries, gene-context support, pathway modules

Old panels reused: old Figure5 association context; old Figure6 database support

New panels required: gene-context neighborhood; GASS tiers; evidence-vs-failure matrix

Exact benchmark/metric: GASS plus gene-context support score

Claim boundary: gene-context prioritization; no causal gene or target validation

Q2 positioning support: CONDITIONAL; needs conservative language

Main risk: limited HS genetic support weakens causal interpretation

Decision: REBUILD_WITH_CAUTION


## Figure 7. Stromal-immune communication and pathway niche transfer

Scientific question: Do candidate NIRG-high contexts converge with inferred communication and pathway niches?

Source data: CellChat outputs, ReactomeGSA outputs, candidate cell-population tables

Old panels reused: old Figure7

New panels required: interaction-to-pathway transfer score; sender/receiver confidence tiers; failure flags

Exact benchmark/metric: pathway/niche transfer score plus FMS

Claim boundary: candidate interaction niche; no causal ligand-receptor mechanism

Q2 positioning support: SUPPORTIVE, not central

Main risk: database-inferred communication can be overread

Decision: REUSE_WITH_METRIC


## Figure 8. Focused virtual perturbation concordance benchmark

Scientific question: Do virtual perturbation downstream programs converge with candidate bulk/spatial/pathway modules?

Source data: scTenifoldKnk outputs, downstream regulated genes, bulk/spatial/pathway modules

Old panels reused: old Figure8

New panels required: PCS matrix; random DRG controls; qPCR/WB handoff-only table in supplement

Exact benchmark/metric: PCS

Claim boundary: virtual perturbation prediction; no real KO/OE effect

Q2 positioning support: SUPPORTIVE only

Main risk: reviewers may reject virtual perturbation if overemphasized

Decision: FOCUS_AND_BOUNDARY_LOCK


## Figure 9. Spatial niche transfer and co-localization benchmark

Scientific question: Does NIRG/cell-context signal transfer to spatial tissue regions or AOIs?

Source data: formal spatial deconvolution, spatial NIRG scores, spot/AOI matrices, histology images where available

Old panels reused: old Figure9 formal spatial deconvolution

New panels required: STS score; coordinate/permutation control if feasible; platform-specific failure panel

Exact benchmark/metric: STS

Claim boundary: spatial transcriptomic transfer/co-localization; no protein localization

Q2 positioning support: YES if robustly controlled; otherwise Q3 support

Main risk: small spatial sample size and resolution mismatch

Decision: REANALYZE_AFTER_DSS_ASS
