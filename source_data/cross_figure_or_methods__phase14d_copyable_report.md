[PHASE 14D COPYABLE REPORT]

1. Completion status:
Completed.

2. Objective:
Mapped existing HS NIRG project outputs into the NIRG-CTB context-transfer scoring framework. This phase did not rerun bulk DEG, ML, scRNA, TWAS, CellChat, ReactomeGSA, scTenifoldKnk, or spatial deconvolution.

3. Output directory:
<LOCAL_WORKSPACE_ROOT>\HS_neurogenic_inflammation_multiomics_project\56_phase14d_CTB_context_transfer_scoring

4. Main output tables:
- 03_cell_context_transfer/CTS_cell_context_transfer_scores.tsv
- 04_signature_stability/MSS_candidate_signature_stability_score.tsv
- 05_genetic_context_support/GASS_gene_association_support_scores.tsv
- 06_niche_pathway_transfer/NTS_niche_pathway_transfer_scores.tsv
- 07_virtual_perturbation_concordance/PCS_virtual_perturbation_concordance_scores.tsv
- 08_spatial_transfer/STS_spatial_transfer_scores.tsv
- 09_figure4_9_rebuild/Figure4_to_9_CTB_rebuild_matrix_phase14d.tsv
- 10_dashboard/Phase14D_CTB_transfer_score_dashboard.png/pdf/svg

5. Top score summary:
- CTS top entities: fibroblasts=0.98; endothelial_cells=0.79; dendritic_cells=0.77; smooth_muscle_pericytes=0.58; schwann_glial=0.50
- MSS score: MSS=0.79
- GASS top genes: PRKCQ=0.36; CXCR4=0.36; CALCRL=0.36; EDN1=0.35; IL1B=0.32
- NTS top celltypes: fibroblasts=1.00; smooth_muscle_pericytes=0.74; endothelial_cells=0.72; schwann_glial=0.70; dendritic_cells=0.70
- PCS top celltypes: fibroblasts=0.95; smooth_muscle_pericytes=0.76; endothelial_cells=0.68; dendritic_cells=0.66; B_cells_plasma=0.59
- STS top celltypes: keratinocytes=0.89; endothelial_cells=0.52; macrophages_monocytes=0.37; smooth_muscle_pericytes=0.31; dendritic_cells=0.28

6. Figure4-9 rebuild decisions:
| new_figure   | new_title                                                    | primary_metric                 |   top_score | source_ready   | reuse_old_figure                      | recommended_action                  | main_risk                                                            | claim_boundary                           | rebuild_priority   |
|:-------------|:-------------------------------------------------------------|:-------------------------------|------------:|:---------------|:--------------------------------------|:------------------------------------|:---------------------------------------------------------------------|:-----------------------------------------|:-------------------|
| Figure4      | Bulk-to-cell context transfer benchmark                      | CTS                            |       0.978 | True           | old Figure1 + Figure2 candidate pool  | REBUILD_AS_CTS_BENCHMARK            | cell-number and annotation inflation; candidate cells only           | candidate cell-context transfer only     | HIGH               |
| Figure5      | Candidate signature stability and calibration-risk benchmark | MSS                            |       0.793 | True           | old Figure3 + Phase7Q                 | REBUILD_AS_MODEL_STABILITY_AUDIT    | AUC high but fixed-threshold utility unstable; controls also perform | candidate signature audit only           | HIGH               |
| Figure6      | Gene-context importance and genetic association support      | GASS plus gene-context support |       0.36  | True           | old Figure5 + Figure6                 | REBUILD_WITH_ASSOCIATION_BOUNDARY   | no tissue-level FDR support for candidate genes                      | association and prioritization only      | MEDIUM             |
| Figure7      | Stromal-immune communication and pathway niche transfer      | NTS                            |       1     | True           | old Figure7                           | REBUILD_AS_NICHE_TRANSFER_BENCHMARK | CellChat/Reactome are inference layers, not mechanisms               | candidate interaction/pathway niche only | MEDIUM_HIGH        |
| Figure8      | Focused virtual perturbation concordance benchmark           | PCS                            |       0.945 | True           | old Figure8                           | REBUILD_AS_PCS_WITH_STRONG_BOUNDARY | virtual KO/OE only; no experimental perturbation                     | virtual perturbation concordance only    | MEDIUM             |
| Figure9      | Spatial niche transfer and co-localization benchmark         | STS                            |       0.891 | True           | formal spatial deconvolution Figure9B | REBUILD_AS_STS_BENCHMARK            | small spatial sample size and transcriptomic co-localization only    | spatial transcriptomic transfer only     | HIGH               |

7. Interpretation:
The strongest CTB-compatible layers are spatial transfer (STS), virtual perturbation concordance (PCS), and niche/pathway transfer (NTS). Cell-context transfer (CTS) is usable but must remain candidate-level. GASS remains weak because TWAS/GWAS support does not reach tissue-level FDR support for the candidate genes.

8. Recommended next phase:
Phase14E_CTB_Figure4_9_Prototype. Generate CTB-style prototype panels for Figures4-9 using the Phase14D scoring tables, then decide which old finalHD panels should be retained, demoted to supplement, or replaced.

9. Claim boundary:
This phase supports context-transfer scoring only. It does not establish diagnostic biomarkers, causal genes, true KO/OE effects, protein localization, clinical utility, drug targets, or drug efficacy.

Generated: 2026-07-06T10:30:34
