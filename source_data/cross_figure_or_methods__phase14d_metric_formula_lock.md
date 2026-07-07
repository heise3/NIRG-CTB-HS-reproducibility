# Phase14D metric formula lock

Phase14D scores are generated only from existing source tables. They are not new differential-expression, ML, TWAS, scRNA, spatial, CellChat, ReactomeGSA or scTenifoldKnk runs.

- CTS: 0.45*scRNA_activity_component + 0.35*scPagwas_component + 0.20*niche_component - 0.05*FMS_cell (bulk-to-cell context transfer only; not pathogenic or causal cell proof)
- MSS: 0.35*nested_auc_component + 0.25*lodo_auc_component + 0.20*threshold_component + 0.20*negative_control_component (candidate signature stability/calibration-risk audit only; not clinical diagnostic model)
- GASS: 0.50*FDR_component + 0.25*nominal_p_component + 0.15*tissue_recurrence_component + 0.10*gene_context_component (association support only; no causal genetic validation without colocalization/fine-mapping)
- NTS: normalized integrated Figure7 CellChat+Reactome+scPagwas support score (candidate interaction/pathway niche only; no causal ligand-receptor mechanism)
- PCS: 0.45*max_virtual_KO_evidence + 0.20*completed_run_component + 0.15*tier1_component + 0.20*DRG_volume_component (virtual perturbation concordance only; not real KO/OE)
- STS: 0.40*positive_colocalization + 0.30*NIRG_high_enrichment + 0.30*RCTD_CARD_concordance - sample_size_penalty (spatial transcriptomic co-localization/transfer only; not protein localization)
- FMS: weighted count of reliability flags; reported beside every metric (risk audit only; not a biological negative conclusion by itself)
