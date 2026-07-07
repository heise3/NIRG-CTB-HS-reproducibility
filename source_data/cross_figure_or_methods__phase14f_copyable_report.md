[PHASE 14F COPYABLE REPORT]

1. Status:
Completed.

2. Objective:
Rewired the manuscript-level Results narrative and Figure1-Figure9 legend set into the NIRG-CTB benchmark framework. This phase did not run new analysis, redraw final figures or change numerical results.

3. Project directories:
project_root: <LOCAL_WORKSPACE_ROOT>\HS_neurogenic_inflammation_multiomics_project
phase14f_output_dir: <LOCAL_WORKSPACE_ROOT>\HS_neurogenic_inflammation_multiomics_project\58_phase14f_CTB_manuscript_results_rewire

4. Key output files:
- 01_input_audit/phase14f_input_audit.md
- 02_results_rewire/CTB_results_outline.md
- 02_results_rewire/CTB_results_full_prose_v0.md
- 02_results_rewire/results_subsection_claim_boundaries.tsv
- 03_figure_legends/Figure1_to_9_CTB_legend_set_v0.md
- 03_figure_legends/legend_claim_boundary_matrix.tsv
- 04_claim_safety/claim_rewrite_table.tsv
- 04_claim_safety/forbidden_claims_and_safe_replacements.md
- 05_manuscript_flow/CTB_results_to_figures_map.tsv
- 06_next_phase/phase14g_execution_instruction.md

5. Rewired Results logic:
Figure1 defines the NIRG-CTB framework. Figure2 and Figure3 lead with specificity and disease-transfer failure modes. Figure4-Figure9 then show where the axis transfers into cell context, model stability, gene-context support, niche/pathway convergence, virtual perturbation concordance and spatial transcriptomic transfer.

6. Key numerical anchors preserved:
- Figure4 CTS top contexts: fibroblasts=0.978; endothelial_cells=0.790; dendritic_cells=0.767; smooth_muscle_pericytes=0.580; schwann_glial=0.501
- Figure5 MSS score: 0.793; LODO balanced accuracy median: 0.500
- Figure6 GASS top genes: PRKCQ=0.360; CXCR4=0.359; CALCRL=0.357; EDN1=0.352; IL1B=0.320
- Figure7 NTS top contexts: fibroblasts=1.000; smooth_muscle_pericytes=0.738; endothelial_cells=0.717; schwann_glial=0.699; dendritic_cells=0.695
- Figure8 PCS top contexts: fibroblasts=0.945; smooth_muscle_pericytes=0.764; endothelial_cells=0.678; dendritic_cells=0.660; B_cells_plasma=0.593
- Figure9 STS top contexts: keratinocytes=0.891; endothelial_cells=0.523; macrophages_monocytes=0.367; smooth_muscle_pericytes=0.313; dendritic_cells=0.282

7. Main claim boundary:
The manuscript can now be written as a benchmark/resource paper, not as a diagnostic biomarker or causal mechanism paper. It can state that NIRG-CTB maps transferability and failure modes of a predefined neurogenic inflammation axis across public HS multi-omics layers. It cannot state that biomarkers, causal genes, true KO/OE effects, protein localization, drug targets or clinical utility have been validated.

8. Next recommended phase:
GO_PHASE14G_CTB_METHODS_SUPPLEMENT_REWIRE
