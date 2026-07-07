# Phase14A input audit

Generated: 2026-07-06 07:59:05

## Required input status

| input_label | exists | size_bytes | note |
| --- | --- | --- | --- |
| full_progress_report | YES | 17866 | read as local evidence |
| copyable_progress_summary | YES | 17866 | read as local evidence |
| project_phase_status_matrix | YES | 2371 | read as local evidence |
| figure_status_matrix | YES | 1330 | read as local evidence |
| data_summary_counts | YES | 237 | read as local evidence |
| cbc_finalHD_legend_set | YES | 2872 | read as local evidence |
| phase7x_copyable_report | YES | 5924 | read as local evidence |
| phase7p_copyable_report | YES | 5093 | read as local evidence |
| phase7q_copyable_report | YES | 6776 | read as local evidence |
| phase12b_finalHD_report | YES | 912 | read as local evidence |
| phase13b_copyable_report | YES | 1349 | read as local evidence |

## Current completed phase status

| stage | status | claim_level |
| --- | --- | --- |
| Phase 0A | Completed | Feasibility only; no result claims |
| Phase 0B | Completed | Input locking, no formal analysis |
| Phase 1A / 1A-R | Completed with repairs | Candidate NIRG-high cell populations only |
| Phase 1B / 1C | Completed | Bulk-supported candidate NIRGs and ML feature pool only |
| Phase 2A / 2A-R | Completed | Candidate signature screening, not clinical diagnostic validation |
| Phase 3A-3F | Completed with TWAS risk | Genetic-transcriptomic association only, not causal validation |
| Phase 4A-4C | Completed | Candidate cell population prioritization |
| Phase 5 / 5B | Completed | Candidate interaction niche only |
| Phase 6 / 6B-6F | Completed | Virtual perturbation prediction only |
| Phase 7P/7Q/7X | Completed | No wet-lab claim added |
| Phase 8-9B | Completed | Candidate spatial co-localization only |
| Phase 10A-10E | Completed | Submission-readiness infrastructure |
| Phase 11A-11C | Completed | Still candidate-prioritization manuscript |
| Phase 12A-12B | Completed | Computational figures only |
| Phase 13A | Completed | Q3/non-OA computational route |
| Phase 13B | Completed | Dataset expansion/specificity control; no new biological conclusion yet |

## Current Figure 1-9 status

| figure | status | main_question | panels | claim_boundary |
| --- | --- | --- | --- | --- |
| Figure1 | finalHD generated | scRNA-level NIRG activity atlas | 5 | candidate cell populations, not causal/key cells |
| Figure2 | finalHD generated | bulk-supported candidate NIRG feature pool | 3 | candidate genes, not validated biomarkers |
| Figure3 | finalHD generated | candidate signature screening and calibration-risk audit | 4 | screening model, not clinical diagnostic model |
| Figure4 | finalHD generated | NIRG axis specificity and sensitivity audit | 3 | axis audit, not definitive specificity proof |
| Figure5 | finalHD generated | immune, pathway and TWAS evidence layer | 3 | association context, not causal genetic validation |
| Figure6 | finalHD generated | multi-layer gene-context prioritization with database support | 3 | priority candidates, not therapeutic targets |
| Figure7 | finalHD generated | candidate interaction and pathway niche | 3 | inferred interaction niche, not mechanism |
| Figure8 | finalHD generated | virtual perturbation handoff | 3 | virtual prediction, not real KO/OE |
| Figure9 | finalHD generated | formal spatial deconvolution and candidate spatial co-localization | 6 | spatial co-localization, not protein localization |

## Phase13B new data-candidate status

Phase13B is the latest data-expansion phase. Local counts from `data_summary_counts.json` are:

- HS GEO rows retrieved: 58
- HS new/refresh candidates: 33
- AD/psoriasis specificity-control rows: 298
- downloaded processed files: 33
- failed download/crawl rows: 3
- frozen NIRG core genes: 31
- frozen NIRG extended genes: 55

These counts support the feasibility of a disease-specificity benchmark, but they do not prove that every candidate dataset is analyzable. Phase14B must triage processed matrices, platform, disease labels, sample independence and skin-source compatibility before computing DSS.

## Data usable for disease-specificity benchmark

The candidate disease-specificity layer can reuse Phase13B HS candidate refresh tables and AD/psoriasis specificity-control candidate tables. Usability requires processed expression matrices, disease/control group metadata, sample-level independence and platform-aware preprocessing. AD and psoriasis datasets are controls for disease specificity, not external HS validation cohorts.

## Old logic components

The following old components are still at risk of looking like a conventional pure-bioinformatics pipeline if not reframed:

1. Bulk differential-expression and candidate-gene overlap by itself.
2. ML feature selection or ANN-style plots without stability and calibration-risk framing.
3. TWAS or scPagwas as if they proved genetic causality.
4. CellChat or Reactome outputs as if they proved mechanisms.
5. scTenifoldKnk virtual perturbation as if it were true KO/OE.
6. Spatial transcriptomic co-localization as if it were protein localization.
7. Drug-prediction branches as if they implied therapeutic efficacy.

## Results reusable for NIRG-CTB

Reusable layers include frozen NIRG core/extended sets, bulk-supported candidate feature pools, scRNA NIRG activity and annotation outputs, Phase7Q ML ablation and negative-control source data, TWAS/GWAS association summaries, CellChat/Reactome niche outputs, scTenifoldKnk virtual perturbation outputs, formal spatial deconvolution outputs, finalHD Figure1-9 files, finalHD legends and Phase13B disease-control candidate inventories.

## Results requiring reanalysis

The key reanalysis items are DSS, ASS, CTS, STS, PCS, GASS rescoring and the FMS failure-mode atlas. The most urgent reanalysis is DSS plus ASS because these define the new benchmark identity.

## Protocol reference audit

All eight requested protocol DOCX files were checked and summarized in `protocol_reference_reading_notes.tsv`. The transferable pattern is benchmark/resource identity with predefined tasks, negative controls, cross-context transfer, metric definitions and failure-mode reporting. The non-transferable pattern is foundation-model training itself; this HS project should not pretend to be a foundation-model paper.
