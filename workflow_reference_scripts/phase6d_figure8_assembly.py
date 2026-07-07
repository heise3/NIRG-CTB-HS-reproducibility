from __future__ import annotations

import csv
import math
import shutil
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import hypergeom


PROJECT_ROOT = Path(__file__).resolve().parents[2]
PHASE_DIR = PROJECT_ROOT / "28_phase6d_figure8_sctenifoldknk_assembly"
PHASE6B_DIR = PROJECT_ROOT / "24_phase6b_sctenifoldknk_longrun"
PHASE6C_DIR = PROJECT_ROOT / "26_phase6c_figure8_light_prep"
PHASE5B_DIR = PROJECT_ROOT / "22_phase5b_figure7_reactomegsa_assembly"
PHASE6_GATE_DIR = PROJECT_ROOT / "23_phase6_sctenifoldknk_gate"
PHASE3F_DIR = PROJECT_ROOT / "17_phase3f_Figure5_rough"
GMT_PATH = PROJECT_ROOT / "16_phase3e_Figure5_bulk_immune_gsea" / "03_gsea" / "gseapy_reactome" / "gene_sets.gmt"
DATA_ROOT = Path("__DATA_ROOT__")

INPUT_AUDIT_DIR = PHASE_DIR / "01_input_audit"
TIER_DIR = PHASE_DIR / "02_run_tiering"
DRG_DIR = PHASE_DIR / "03_drg_convergence"
PATHWAY_DIR = PHASE_DIR / "04_pathway_convergence"
SOURCE_DIR = PHASE_DIR / "05_source_data"
FIG_DIR = PHASE_DIR / "06_figures"
PANEL_DIR = FIG_DIR / "panels"
REPORT_DIR = PHASE_DIR / "07_reports"
LOG_DIR = PHASE_DIR / "99_logs"


def now() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def mkdirs() -> None:
    for directory in [
        INPUT_AUDIT_DIR,
        TIER_DIR,
        DRG_DIR,
        PATHWAY_DIR,
        SOURCE_DIR,
        FIG_DIR,
        PANEL_DIR,
        REPORT_DIR,
        LOG_DIR,
    ]:
        directory.mkdir(parents=True, exist_ok=True)


def log(message: str) -> None:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    with (LOG_DIR / "phase6d_runtime_log.md").open("a", encoding="utf-8") as handle:
        handle.write(f"{now()} | {message}\n")


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def safe_float(value, default=np.nan) -> float:
    try:
        if value is None or value == "":
            return default
        return float(value)
    except Exception:
        return default


def safe_int(value, default=0) -> int:
    try:
        if value is None or value == "":
            return default
        return int(float(value))
    except Exception:
        return default


def bh_adjust(pvalues: list[float]) -> list[float]:
    n = len(pvalues)
    if n == 0:
        return []
    order = np.argsort(np.array(pvalues, dtype=float))
    adjusted = np.empty(n, dtype=float)
    prev = 1.0
    for rank_from_end, idx in enumerate(order[::-1], start=1):
        rank = n - rank_from_end + 1
        p = pvalues[idx]
        val = min(prev, p * n / rank)
        adjusted[idx] = val
        prev = val
    return adjusted.tolist()


def read_gmt(path: Path) -> dict[str, set[str]]:
    gene_sets: dict[str, set[str]] = {}
    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            term = parts[0]
            genes = {g.strip().upper() for g in parts[2:] if g.strip()}
            if 10 <= len(genes) <= 500:
                gene_sets[term] = genes
    return gene_sets


def shorten_term(term: str, max_len: int = 44) -> str:
    clean = term.replace("REACTOME_", "").replace("_", " ").title()
    if len(clean) <= max_len:
        return clean
    return clean[: max_len - 3].rstrip() + "..."


def figure7_cell_class(decision: str) -> tuple[str, float]:
    if decision == "primary_candidate_interaction_pathway_niche":
        return "primary", 3.0
    if decision == "secondary_candidate_interaction_pathway_niche":
        return "secondary", 2.0
    if decision:
        return "not_prioritized", 0.5
    return "not_listed", 0.0


def load_inputs() -> dict[str, pd.DataFrame]:
    run_summary = read_tsv(PHASE6B_DIR / "03_results_summary" / "phase6b_run_status_summary.tsv")
    fig7 = read_tsv(PHASE5B_DIR / "04_integrated_evidence" / "figure7_integrated_candidate_cell_evidence.tsv")
    gene_pool = read_tsv(PHASE6_GATE_DIR / "03_candidate_gene_pool" / "phase6_candidate_gene_pool.tsv")
    overlap = read_tsv(PHASE3F_DIR / "01_panel_source_data" / "Figure5E_NIRG_ML_TWAS_overlap_phase3f.tsv")
    queue = read_tsv(PHASE6B_DIR / "01_run_queue" / "phase6b_locked_top40_queue.tsv")
    return {"run_summary": run_summary, "fig7": fig7, "gene_pool": gene_pool, "overlap": overlap, "queue": queue}


def input_audit(inputs: dict[str, pd.DataFrame]) -> None:
    rows = []
    path_map = {
        "phase6b_run_status_summary": PHASE6B_DIR / "03_results_summary" / "phase6b_run_status_summary.tsv",
        "figure7_integrated_evidence": PHASE5B_DIR / "04_integrated_evidence" / "figure7_integrated_candidate_cell_evidence.tsv",
        "phase6_candidate_gene_pool": PHASE6_GATE_DIR / "03_candidate_gene_pool" / "phase6_candidate_gene_pool.tsv",
        "figure5_overlap": PHASE3F_DIR / "01_panel_source_data" / "Figure5E_NIRG_ML_TWAS_overlap_phase3f.tsv",
        "reactome_gmt": GMT_PATH,
        "figure8_blueprint_v0": PHASE6C_DIR / "03_figure8_blueprint" / "Figure8_panel_blueprint_v0.md",
    }
    for name, path in path_map.items():
        rows.append(
            {
                "input_name": name,
                "path": str(path),
                "exists": str(path.exists()),
                "size_bytes": path.stat().st_size if path.exists() else "",
                "decision": "USE" if path.exists() else "MISSING",
            }
        )
    write_tsv(pd.DataFrame(rows), INPUT_AUDIT_DIR / "phase6d_input_audit.tsv")


def load_drg_tables(run_summary: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    drg_rows = []
    network_rows = []
    for _, row in run_summary.iterrows():
        run_id = row["run_id"]
        run_dir = PHASE6B_DIR / "02_dataset_runs" / run_id
        drg_path = Path(row.get("drg_path", ""))
        if not drg_path.exists():
            drg_path = run_dir / f"{run_id}__DRG.tsv"
        network_path = run_dir / f"{run_id}__focused_network_gene_universe.tsv"
        if network_path.exists():
            net = read_tsv(network_path)
            for gene in net.get("gene_symbol", pd.Series(dtype=str)).tolist():
                if gene:
                    network_rows.append({"run_id": run_id, "gene_symbol": gene.upper()})
        if drg_path.exists():
            drg = read_tsv(drg_path)
            for col in ["distance", "Z", "FC", "p.value", "p.adj"]:
                if col in drg.columns:
                    drg[col] = pd.to_numeric(drg[col], errors="coerce")
            drg["gene"] = drg["gene"].astype(str).str.upper()
            drg["run_id"] = run_id
            drg["accession"] = row["accession"]
            drg["celltype"] = row["celltype"]
            drg["knockout_gene"] = row["gene_symbol"]
            drg_rows.append(drg)
    all_drg = pd.concat(drg_rows, ignore_index=True) if drg_rows else pd.DataFrame()
    network = pd.DataFrame(network_rows)
    return all_drg, network


def build_run_tiering(inputs: dict[str, pd.DataFrame], all_drg: pd.DataFrame) -> pd.DataFrame:
    run_summary = inputs["run_summary"].copy()
    fig7 = inputs["fig7"].copy()
    gene_pool = inputs["gene_pool"].copy()
    overlap = inputs["overlap"].copy()

    fig7_by_cell = {}
    for _, row in fig7.iterrows():
        cell_class, cell_weight = figure7_cell_class(row.get("figure7_decision", ""))
        fig7_by_cell[row["celltype"]] = {
            "figure7_decision": row.get("figure7_decision", ""),
            "figure7_cell_class": cell_class,
            "figure7_cell_weight": cell_weight,
            "figure7_integrated_support_score": safe_float(row.get("integrated_support_score", "")),
            "figure7_top_reactome_terms": row.get("top_reactome_terms", ""),
        }

    gene_pool_by_gene = {}
    for _, row in gene_pool.iterrows():
        gene_pool_by_gene[row["gene_symbol"].upper()] = {
            "gene_pool_decision": row.get("gene_pool_decision", ""),
            "gate_priority": safe_int(row.get("gate_priority", ""), 9),
            "nirg_set": row.get("nirg_set", ""),
            "in_phase2a_consensus_signature": row.get("in_phase2a_consensus_signature", ""),
            "in_phase1c_ml_primary_pool": row.get("in_phase1c_ml_primary_pool", ""),
            "in_wb_qpcr_assay_panel": row.get("in_wb_qpcr_assay_panel", ""),
        }

    overlap_genes = set()
    twas_genes = set()
    primary_ml_genes = set()
    if "gene_name" in overlap.columns:
        for _, row in overlap.iterrows():
            sym = str(row.get("gene_name", "")).upper()
            if not sym:
                continue
            overlap_genes.add(sym)
            if str(row.get("is_ML_primary_candidate", "")).lower() == "true":
                primary_ml_genes.add(sym)
            if safe_float(row.get("pvalue", ""), 1.0) < 0.1:
                twas_genes.add(sym)

    top_drg_by_run = {}
    sig_drg_by_run = {}
    if not all_drg.empty:
        all_drg["is_sig"] = all_drg["p.value"].fillna(1.0) < 0.05
        for run_id, sub in all_drg.groupby("run_id"):
            sig = sub[sub["is_sig"]].copy()
            sig_drg_by_run[run_id] = set(sig["gene"].astype(str).str.upper())
            top = sig.sort_values(["p.value", "p.adj", "distance"], ascending=[True, True, False]).head(20)
            top_drg_by_run[run_id] = ";".join(top["gene"].tolist())

    rows = []
    for _, row in run_summary.iterrows():
        run_id = row["run_id"]
        gene = row["gene_symbol"].upper()
        celltype = row["celltype"]
        cell_info = fig7_by_cell.get(celltype, {})
        gene_info = gene_pool_by_gene.get(gene, {})
        sig_n = safe_int(row.get("significant_drg_n", "0"))
        drg_n = safe_int(row.get("drg_n", "0"))
        max_network_genes = safe_int(row.get("max_network_genes", "0"))
        cells_used = safe_int(row.get("cells_used", "0"))
        fallback = max_network_genes < 3000
        cell_weight = safe_float(cell_info.get("figure7_cell_weight", 0.0), 0.0)
        gate_priority = safe_int(gene_info.get("gate_priority", 9), 9)
        gene_weight = {1: 3.0, 2: 2.0, 3: 1.0}.get(gate_priority, 0.5)
        drg_weight = min(sig_n / 200.0, 1.25) * 2.0
        overlap_weight = 0.0
        if gene in primary_ml_genes:
            overlap_weight += 1.0
        if gene in twas_genes:
            overlap_weight += 0.5
        if gene in overlap_genes:
            overlap_weight += 0.25
        fallback_penalty = 0.5 if fallback else 0.0
        evidence_score = cell_weight + gene_weight + drg_weight + overlap_weight - fallback_penalty

        if str(row["status"]) != "completed":
            tier = "Failed_or_unusable"
            main_use = "Failure audit"
        elif fallback:
            tier = "Tier2_supplement"
            main_use = "Supplementary/fallback sensitivity"
        elif cell_info.get("figure7_cell_class") == "primary" and gate_priority <= 2 and sig_n >= 100:
            tier = "Tier1_main"
            main_use = "Main Figure8"
        elif cell_info.get("figure7_cell_class") in {"primary", "secondary"} and sig_n >= 50:
            tier = "Tier1_main" if evidence_score >= 6.0 else "Tier2_supplement"
            main_use = "Main Figure8" if tier == "Tier1_main" else "Supplementary Figure8"
        elif sig_n >= 50:
            tier = "Tier2_supplement"
            main_use = "Supplementary Figure8"
        else:
            tier = "Archive_only"
            main_use = "Archive/source data only"

        rows.append(
            {
                "run_id": run_id,
                "accession": row["accession"],
                "celltype": celltype,
                "knockout_gene": gene,
                "status": row["status"],
                "cells_used": cells_used,
                "max_network_genes": max_network_genes,
                "drg_n": drg_n,
                "significant_drg_n": sig_n,
                "fallback_parameter_flag": "YES" if fallback else "NO",
                "figure7_cell_class": cell_info.get("figure7_cell_class", "not_listed"),
                "figure7_decision": cell_info.get("figure7_decision", ""),
                "figure7_integrated_support_score": cell_info.get("figure7_integrated_support_score", ""),
                "gene_pool_decision": gene_info.get("gene_pool_decision", ""),
                "gate_priority": gate_priority,
                "nirg_set": gene_info.get("nirg_set", ""),
                "in_phase2a_consensus_signature": gene_info.get("in_phase2a_consensus_signature", ""),
                "in_phase1c_ml_primary_pool": gene_info.get("in_phase1c_ml_primary_pool", ""),
                "in_wb_qpcr_assay_panel": gene_info.get("in_wb_qpcr_assay_panel", ""),
                "twas_nominal_support": "YES" if gene in twas_genes else "NO",
                "evidence_score": round(evidence_score, 3),
                "tier": tier,
                "main_use": main_use,
                "top20_sig_drg_genes": top_drg_by_run.get(run_id, ""),
                "claim_boundary": "focused virtual knockout prediction only; not causal proof",
            }
        )
    tier_order = {"Tier1_main": 0, "Tier2_supplement": 1, "Archive_only": 2, "Failed_or_unusable": 3}
    tier_df = pd.DataFrame(rows)
    tier_df["_tier_order"] = tier_df["tier"].map(tier_order).fillna(9)
    tier_df = tier_df.sort_values(["_tier_order", "evidence_score", "significant_drg_n"], ascending=[True, False, False])
    tier_df = tier_df.drop(columns=["_tier_order"])
    write_tsv(tier_df, TIER_DIR / "Figure8_scTenifoldKnk_run_tiering.tsv")
    write_tsv(tier_df, SOURCE_DIR / "Figure8C_tiering_source_data.tsv")
    return tier_df


def build_drg_convergence(all_drg: pd.DataFrame, tier_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    drg = all_drg.copy()
    drg["is_sig"] = drg["p.value"].fillna(1.0) < 0.05
    sig = drg[drg["is_sig"]].copy()
    sig["abs_z"] = sig["Z"].abs()
    summary = (
        sig.groupby("gene")
        .agg(
            supporting_runs_n=("run_id", "nunique"),
            supporting_celltypes_n=("celltype", "nunique"),
            mean_abs_z=("abs_z", "mean"),
            max_abs_z=("abs_z", "max"),
            min_p_value=("p.value", "min"),
            knockout_contexts=("knockout_gene", lambda x: ";".join(sorted(set(map(str, x))))),
            celltype_contexts=("celltype", lambda x: ";".join(sorted(set(map(str, x))))),
        )
        .reset_index()
    )
    summary["convergence_score"] = (
        summary["supporting_runs_n"] * 2
        + summary["supporting_celltypes_n"]
        + np.minimum(summary["mean_abs_z"].fillna(0), 6) / 2
        + (-np.log10(summary["min_p_value"].replace(0, np.nextafter(0, 1))).clip(upper=20)) / 5
    )
    summary = summary.sort_values(["supporting_runs_n", "convergence_score"], ascending=[False, False])
    write_tsv(summary, DRG_DIR / "Figure8_convergent_DRG_gene_summary.tsv")
    write_tsv(summary.head(200), SOURCE_DIR / "Figure8D_convergent_DRG_source_data.tsv")

    tier1_runs = set(tier_df.loc[tier_df["tier"] == "Tier1_main", "run_id"])
    top_genes = summary.head(25)["gene"].tolist()
    heat = sig[sig["gene"].isin(top_genes)].copy()
    heat["cell_gene"] = heat["celltype"] + "|" + heat["knockout_gene"]
    heat_pivot = heat.pivot_table(index="gene", columns="cell_gene", values="Z", aggfunc="mean", fill_value=0)
    heat_pivot = heat_pivot.reindex(top_genes)
    heat_long = heat_pivot.reset_index().melt(id_vars="gene", var_name="celltype_knockout", value_name="mean_Z")
    write_tsv(heat_long, SOURCE_DIR / "Figure8D_heatmap_source_data.tsv")

    per_cell = (
        sig.groupby(["celltype", "knockout_gene"])
        .agg(
            sig_drg_n=("gene", "nunique"),
            mean_abs_z=("abs_z", "mean"),
            top_genes=("gene", lambda x: ";".join(list(dict.fromkeys(map(str, x)))[:10])),
        )
        .reset_index()
    )
    write_tsv(per_cell, DRG_DIR / "Figure8_DRG_summary_by_cell_gene.tsv")
    return summary, heat_long, per_cell


def run_reactome_ora(all_drg: pd.DataFrame, network: pd.DataFrame, gene_sets: dict[str, set[str]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    drg = all_drg.copy()
    drg["is_sig"] = drg["p.value"].fillna(1.0) < 0.05
    network_by_run = {run: set(sub["gene_symbol"].astype(str).str.upper()) for run, sub in network.groupby("run_id")}
    rows = []
    for run_id, sub in drg.groupby("run_id"):
        background = network_by_run.get(run_id, set(sub["gene"].astype(str).str.upper()))
        hits = set(sub.loc[sub["is_sig"], "gene"].astype(str).str.upper())
        hits = hits & background
        m = len(background)
        n = len(hits)
        if m < 100 or n < 5:
            continue
        meta = sub.iloc[0]
        pvals = []
        tmp = []
        for term, genes in gene_sets.items():
            term_genes = genes & background
            k_pop = len(term_genes)
            overlap = hits & term_genes
            k = len(overlap)
            if k < 3 or k_pop < 10:
                continue
            p = float(hypergeom.sf(k - 1, m, k_pop, n))
            pvals.append(p)
            fold = (k / n) / (k_pop / m) if n and k_pop else np.nan
            tmp.append(
                {
                    "run_id": run_id,
                    "accession": meta["accession"],
                    "celltype": meta["celltype"],
                    "knockout_gene": meta["knockout_gene"],
                    "reactome_term": term,
                    "term_short": shorten_term(term),
                    "background_n": m,
                    "hit_n": n,
                    "term_background_n": k_pop,
                    "overlap_n": k,
                    "fold_enrichment": fold,
                    "p_value": p,
                    "overlap_genes": ";".join(sorted(overlap)),
                }
            )
        if tmp:
            adj = bh_adjust(pvals)
            for record, fdr in zip(tmp, adj):
                record["fdr_bh_within_run"] = fdr
                rows.append(record)
    ora = pd.DataFrame(rows)
    if ora.empty:
        return ora, pd.DataFrame()
    ora = ora.sort_values(["fdr_bh_within_run", "p_value", "fold_enrichment"], ascending=[True, True, False])
    write_tsv(ora, PATHWAY_DIR / "Figure8_reactome_ORA_by_run.tsv")
    write_tsv(ora, SOURCE_DIR / "Figure8E_reactome_ORA_full_source_data.tsv")

    sig = ora[ora["fdr_bh_within_run"] < 0.05].copy()
    conv = (
        sig.groupby("reactome_term")
        .agg(
            term_short=("term_short", "first"),
            supporting_runs_n=("run_id", "nunique"),
            supporting_celltypes_n=("celltype", "nunique"),
            knockout_genes=("knockout_gene", lambda x: ";".join(sorted(set(map(str, x))))),
            celltypes=("celltype", lambda x: ";".join(sorted(set(map(str, x))))),
            min_fdr=("fdr_bh_within_run", "min"),
            mean_fold_enrichment=("fold_enrichment", "mean"),
            max_overlap_n=("overlap_n", "max"),
            overlap_gene_union=("overlap_genes", lambda x: ";".join(sorted(set(";".join(x).split(";")) - {""}))),
        )
        .reset_index()
    )
    conv["pathway_convergence_score"] = (
        conv["supporting_runs_n"] * 2
        + conv["supporting_celltypes_n"]
        + np.minimum(conv["mean_fold_enrichment"].fillna(0), 20) / 4
        + (-np.log10(conv["min_fdr"].replace(0, np.nextafter(0, 1))).clip(upper=20)) / 4
    )
    generic_patterns = [
        "DEVELOPMENTAL_CELL_LINEAGES",
        "PANCREATIC_DUCTAL",
        "NEPHRON",
        "RHO_GTPASES_ACTIVATE",
    ]
    conv["display_priority"] = np.where(
        conv["reactome_term"].str.contains("|".join(generic_patterns), case=False, regex=True),
        "full_table_only",
        "display_candidate",
    )
    conv = conv.sort_values(
        ["display_priority", "supporting_runs_n", "pathway_convergence_score"],
        ascending=[True, False, False],
    )
    write_tsv(conv, PATHWAY_DIR / "Figure8_reactome_pathway_convergence.tsv")
    write_tsv(conv.head(100), SOURCE_DIR / "Figure8E_pathway_convergence_source_data.tsv")
    return ora, conv


def build_alignment_tables(tier_df: pd.DataFrame, pathway_conv: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    alignment = (
        tier_df.groupby("celltype")
        .agg(
            completed_runs_n=("run_id", "count"),
            tier1_runs_n=("tier", lambda x: sum(v == "Tier1_main" for v in x)),
            tier2_runs_n=("tier", lambda x: sum(v == "Tier2_supplement" for v in x)),
            max_evidence_score=("evidence_score", "max"),
            total_sig_drg_n=("significant_drg_n", lambda x: sum(pd.to_numeric(x, errors="coerce").fillna(0))),
            knockout_genes=("knockout_gene", lambda x: ";".join(sorted(set(map(str, x))))),
            figure7_decision=("figure7_decision", "first"),
            figure7_cell_class=("figure7_cell_class", "first"),
        )
        .reset_index()
    )
    alignment = alignment.sort_values(["tier1_runs_n", "max_evidence_score"], ascending=[False, False])
    write_tsv(alignment, SOURCE_DIR / "Figure8F_Figure7_alignment_source_data.tsv")

    handoff = tier_df[
        [
            "celltype",
            "knockout_gene",
            "tier",
            "evidence_score",
            "in_wb_qpcr_assay_panel",
            "fallback_parameter_flag",
            "significant_drg_n",
            "top20_sig_drg_genes",
        ]
    ].copy()
    handoff["validation_priority"] = np.where(
        (handoff["tier"] == "Tier1_main") & (handoff["in_wb_qpcr_assay_panel"].astype(str).str.lower() == "true"),
        "qPCR/WB expression follow-up candidate",
        np.where(handoff["tier"] == "Tier1_main", "qPCR expression follow-up candidate", "supplementary/no immediate assay"),
    )
    handoff["claim_boundary"] = "experimental follow-up would test expression, not prove computational causality"
    tier_order = {"Tier1_main": 0, "Tier2_supplement": 1, "Archive_only": 2, "Failed_or_unusable": 3}
    handoff["_tier_order"] = handoff["tier"].map(tier_order).fillna(9)
    handoff = handoff.sort_values(["_tier_order", "evidence_score"], ascending=[True, False]).drop(columns=["_tier_order"])
    write_tsv(handoff, SOURCE_DIR / "Figure8H_validation_handoff_source_data.tsv")
    return alignment, handoff


def set_plot_style() -> None:
    sns.set_theme(style="whitegrid", context="paper")
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8,
            "axes.titlesize": 9,
            "axes.labelsize": 8,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )


def save_panel(fig: plt.Figure, stem: str) -> None:
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(PANEL_DIR / f"{stem}.{ext}", bbox_inches="tight")
    plt.close(fig)


def create_figures(tier_df: pd.DataFrame, drg_summary: pd.DataFrame, heat_long: pd.DataFrame, pathway_conv: pd.DataFrame, alignment: pd.DataFrame, handoff: pd.DataFrame) -> None:
    set_plot_style()
    tier_palette = {
        "Tier1_main": "#0072B2",
        "Tier2_supplement": "#009E73",
        "Archive_only": "#999999",
        "Failed_or_unusable": "#D55E00",
    }

    # Figure8A
    fig, ax = plt.subplots(figsize=(4.6, 2.8))
    design_counts = pd.DataFrame(
        [
            {"category": "Total runs", "count": len(tier_df)},
            {"category": "3000-gene main", "count": int((tier_df["max_network_genes"].astype(int) >= 3000).sum())},
            {"category": "Fallback", "count": int((tier_df["fallback_parameter_flag"] == "YES").sum())},
        ]
    )
    sns.barplot(data=design_counts, y="category", x="count", color="#0072B2", ax=ax)
    ax.set_xlabel("Run count")
    ax.set_ylabel("")
    ax.set_title("Focused-network virtual knockout design")
    for p in ax.patches:
        ax.text(p.get_width() + 0.3, p.get_y() + p.get_height() / 2, f"{int(p.get_width())}", va="center")
    save_panel(fig, "Figure8A_run_design")
    write_tsv(design_counts, SOURCE_DIR / "Figure8A_run_design_source_data.tsv")

    # Figure8B
    fig, ax = plt.subplots(figsize=(4.2, 3.0))
    status_counts = tier_df["status"].value_counts().rename_axis("status").reset_index(name="count")
    sns.barplot(data=status_counts, y="status", x="count", color="#009E73", ax=ax)
    ax.set_xlabel("Run count")
    ax.set_ylabel("")
    ax.set_title("Run completion audit")
    for p in ax.patches:
        ax.text(p.get_width() + 0.3, p.get_y() + p.get_height() / 2, f"{int(p.get_width())}", va="center")
    save_panel(fig, "Figure8B_run_audit")
    write_tsv(status_counts, SOURCE_DIR / "Figure8B_run_audit_source_data.tsv")

    # Figure8C
    plot_c = tier_df.sort_values("evidence_score", ascending=False).head(18).copy()
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    plot_c["label"] = plot_c["celltype"] + " | " + plot_c["knockout_gene"]
    sns.barplot(data=plot_c, y="label", x="evidence_score", hue="tier", dodge=False, palette=tier_palette, ax=ax)
    ax.set_xlabel("Evidence score")
    ax.set_ylabel("")
    ax.set_title("Virtual knockout evidence tiering")
    ax.legend(frameon=False, loc="lower right")
    save_panel(fig, "Figure8C_tiering")

    # Figure8D
    pivot = heat_long.pivot(index="gene", columns="celltype_knockout", values="mean_Z").fillna(0)
    top_cols = (
        pivot.abs().sum(axis=0).sort_values(ascending=False).head(18).index.tolist()
        if pivot.shape[1] > 18
        else pivot.columns.tolist()
    )
    fig, ax = plt.subplots(figsize=(8.8, 6.0))
    sns.heatmap(pivot[top_cols], cmap="RdBu_r", center=0, vmin=-6, vmax=6, linewidths=0.2, cbar_kws={"label": "Mean Z"}, ax=ax)
    ax.set_title("Convergent DRG signal across virtual knockouts")
    ax.set_xlabel("Cell type | knockout")
    ax.set_ylabel("Convergent DRG")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
    save_panel(fig, "Figure8D_convergent_DRG_heatmap")

    # Figure8E
    plot_e = pathway_conv[pathway_conv["display_priority"] == "display_candidate"].head(16).copy()
    if plot_e.empty:
        plot_e = pathway_conv.head(16).copy()
    fig, ax = plt.subplots(figsize=(7.5, 5.0))
    if not plot_e.empty:
        sns.scatterplot(
            data=plot_e,
            y="term_short",
            x="supporting_runs_n",
            size="mean_fold_enrichment",
            hue=-np.log10(plot_e["min_fdr"].replace(0, np.nextafter(0, 1))),
            palette="viridis",
            sizes=(30, 220),
            ax=ax,
            legend="brief",
        )
    ax.set_xlabel("Supporting knockout runs")
    ax.set_ylabel("")
    ax.set_title("Reactome convergence among significant DRGs")
    ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left")
    save_panel(fig, "Figure8E_pathway_convergence")

    # Figure8F
    plot_f = alignment.head(10).copy()
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    sns.scatterplot(
        data=plot_f,
        x="max_evidence_score",
        y="celltype",
        size="total_sig_drg_n",
        hue="figure7_cell_class",
        palette={"primary": "#0072B2", "secondary": "#009E73", "not_listed": "#999999", "not_prioritized": "#999999"},
        sizes=(60, 320),
        ax=ax,
    )
    ax.set_xlabel("Max Figure8 evidence score")
    ax.set_ylabel("")
    ax.set_title("Alignment with Figure7 candidate niches")
    ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left")
    save_panel(fig, "Figure8F_Figure7_alignment")

    # Figure8G
    tier_order_list = ["Tier1_main", "Tier2_supplement", "Archive_only", "Failed_or_unusable"]
    plot_g = tier_df.groupby(["tier", "fallback_parameter_flag"]).size().reset_index(name="count")
    plot_g["tier"] = pd.Categorical(plot_g["tier"], categories=tier_order_list, ordered=True)
    plot_g = plot_g.sort_values("tier")
    fig, ax = plt.subplots(figsize=(4.5, 3.4))
    sns.barplot(data=plot_g, x="tier", y="count", hue="fallback_parameter_flag", palette=["#0072B2", "#D55E00"], ax=ax)
    ax.set_xlabel("")
    ax.set_ylabel("Run count")
    ax.set_title("Tier distribution and fallback audit")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=25, ha="right")
    ax.legend(title="Fallback", frameon=False)
    save_panel(fig, "Figure8G_tier_fallback_audit")
    write_tsv(plot_g, SOURCE_DIR / "Figure8G_tier_fallback_source_data.tsv")

    # Figure8H
    plot_h = handoff.head(14).copy()
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    plot_h["label"] = plot_h["celltype"] + " | " + plot_h["knockout_gene"]
    sns.barplot(data=plot_h, y="label", x="evidence_score", hue="validation_priority", dodge=False, ax=ax)
    ax.set_xlabel("Evidence score")
    ax.set_ylabel("")
    ax.set_title("Validation handoff candidates")
    ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left")
    save_panel(fig, "Figure8H_validation_handoff")

    # Combined Figure8 rough
    fig = plt.figure(figsize=(14, 16))
    gs = fig.add_gridspec(4, 2, height_ratios=[0.9, 1.2, 1.25, 1.0], hspace=0.55, wspace=0.35)
    axes = [fig.add_subplot(gs[i, j]) for i in range(4) for j in range(2)]
    letters = list("ABCDEFGH")

    sns.barplot(data=design_counts, y="category", x="count", color="#0072B2", ax=axes[0])
    axes[0].set_title("A  Focused-network design")
    axes[0].set_xlabel("Run count")
    axes[0].set_ylabel("")

    sns.barplot(data=status_counts, y="status", x="count", color="#009E73", ax=axes[1])
    axes[1].set_title("B  Completion audit")
    axes[1].set_xlabel("Run count")
    axes[1].set_ylabel("")

    sns.barplot(data=plot_c.head(12), y="label", x="evidence_score", hue="tier", dodge=False, palette=tier_palette, ax=axes[2])
    axes[2].set_title("C  Evidence tiering")
    axes[2].set_xlabel("Evidence score")
    axes[2].set_ylabel("")
    axes[2].legend(frameon=False, fontsize=6)

    sns.heatmap(pivot[top_cols[:12]], cmap="RdBu_r", center=0, vmin=-6, vmax=6, linewidths=0.2, cbar_kws={"label": "Mean Z"}, ax=axes[3])
    axes[3].set_title("D  DRG convergence")
    axes[3].set_xlabel("")
    axes[3].set_ylabel("")
    axes[3].set_xticklabels(axes[3].get_xticklabels(), rotation=45, ha="right", fontsize=5)
    axes[3].set_yticklabels(axes[3].get_yticklabels(), fontsize=5)

    if not plot_e.empty:
        sns.scatterplot(
            data=plot_e.head(10),
            y="term_short",
            x="supporting_runs_n",
            size="mean_fold_enrichment",
            hue=-np.log10(plot_e.head(10)["min_fdr"].replace(0, np.nextafter(0, 1))),
            palette="viridis",
            sizes=(30, 180),
            ax=axes[4],
            legend=False,
        )
    axes[4].set_title("E  Reactome convergence")
    axes[4].set_xlabel("Supporting runs")
    axes[4].set_ylabel("")

    sns.scatterplot(
        data=plot_f,
        x="max_evidence_score",
        y="celltype",
        size="total_sig_drg_n",
        hue="figure7_cell_class",
        palette={"primary": "#0072B2", "secondary": "#009E73", "not_listed": "#999999", "not_prioritized": "#999999"},
        sizes=(40, 220),
        ax=axes[5],
        legend=False,
    )
    axes[5].set_title("F  Figure7 alignment")
    axes[5].set_xlabel("Max evidence score")
    axes[5].set_ylabel("")

    sns.barplot(data=plot_g, x="tier", y="count", hue="fallback_parameter_flag", palette=["#0072B2", "#D55E00"], ax=axes[6])
    axes[6].set_title("G  Tier/fallback audit")
    axes[6].set_xlabel("")
    axes[6].set_ylabel("Run count")
    axes[6].tick_params(axis="x", rotation=25)
    axes[6].legend(frameon=False, fontsize=6)

    sns.barplot(data=plot_h.head(8), y="label", x="evidence_score", hue="validation_priority", dodge=False, ax=axes[7])
    axes[7].set_title("H  Validation handoff")
    axes[7].set_xlabel("Evidence score")
    axes[7].set_ylabel("")
    axes[7].legend(frameon=False, fontsize=6)

    for ax in axes:
        ax.grid(True, axis="x", alpha=0.2)
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(FIG_DIR / f"Figure8_scTenifoldKnk_rough_phase6d.{ext}", bbox_inches="tight")
    plt.close(fig)


def write_reports(tier_df: pd.DataFrame, drg_summary: pd.DataFrame, pathway_conv: pd.DataFrame, handoff: pd.DataFrame) -> None:
    tier_counts = tier_df["tier"].value_counts().to_dict()
    fallback_n = int((tier_df["fallback_parameter_flag"] == "YES").sum())
    tier1 = tier_df[tier_df["tier"] == "Tier1_main"].copy()
    top_tier1 = tier1.sort_values("evidence_score", ascending=False).head(10)
    top_pathways = pathway_conv.head(10)

    panel_note = """# Figure8 panel design note

Figure8 is designed as an evidence-ladder figure for focused scTenifoldKnk virtual knockout predictions.

- Figure8A shows the focused-network design and queue scope.
- Figure8B documents completion and fallback status.
- Figure8C ranks virtual knockout runs by multi-layer evidence.
- Figure8D summarizes convergent downstream-regulated genes (DRGs).
- Figure8E summarizes Reactome pathway convergence from significant DRGs.
- Figure8F aligns Figure8 virtual perturbation results with Figure7 candidate interaction/pathway niches.
- Figure8G makes the tier and fallback audit visible.
- Figure8H hands off candidates to qPCR/WB planning without causal overclaiming.

JAK1 was completed using a memory-conservative fallback setting (800 cells, 2000 focused-network genes), so it is retained as a sensitivity/fallback result rather than treated as identical to 3000-gene main runs.
"""
    (REPORT_DIR / "Figure8_panel_design_note.md").write_text(panel_note, encoding="utf-8")

    legend = """# Figure8 rough legend

Figure8. Focused virtual knockout analysis nominates candidate downstream regulatory programs in HS NIRG-associated cellular niches. (A) Design summary of the 40-run scTenifoldKnk queue. (B) Completion audit. (C) Multi-layer tiering of virtual knockout runs using Figure7 candidate-niche support, candidate-gene priority, significant DRG burden, and fallback status. (D) Heatmap of recurrent significant DRG Z scores across selected virtual knockout contexts. (E) Reactome over-representation convergence among significant DRGs using each run's focused network as background. (F) Alignment between Figure8 evidence and Figure7 candidate interaction/pathway niche classes. (G) Tier distribution and fallback-parameter audit. (H) Candidate handoff for qPCR/WB prioritization.

All panels represent computational virtual perturbation predictions only. They do not establish causal gene function, true pathogenic cell identity, clinical diagnostic value, or drug efficacy.
"""
    (REPORT_DIR / "Figure8_rough_legend.md").write_text(legend, encoding="utf-8")

    boundary = """# Figure8 interpretation boundary

Allowed language:
- candidate downstream-regulated genes
- focused virtual knockout prediction
- candidate regulatory program
- candidate interaction/pathway niche alignment
- qPCR/WB follow-up candidate

Not allowed:
- causal gene
- proven key cell
- validated therapeutic target
- drug efficacy
- clinical diagnostic biomarker
- confirmed spatial mechanism

Specific caveat:
JAK1 is a fallback run using 800 cells and 2000 focused-network genes after the 3000-gene run failed due to memory allocation. It should be marked as sensitivity/fallback evidence.
"""
    (REPORT_DIR / "Figure8_interpretation_boundary.md").write_text(boundary, encoding="utf-8")

    quality = """# Figure8 quality audit

1. Each panel answers a specific question: PASS.
2. Each panel has source data: PASS.
3. Completion and fallback status are visible: PASS.
4. Figure avoids 3D and decorative effects: PASS.
5. Color palette is restrained and colorblind-aware: PASS.
6. Claim boundary is explicit: PASS.
7. Remaining issue: combined rough figure is a draft and should be manually refined after manuscript layout.
8. Remaining issue: Reactome ORA is pathway-prioritization evidence and not mechanistic proof.
9. Remaining issue: JAK1 fallback settings must be retained in methods and legend.
10. Recommendation: proceed to Figure8 refinement and manuscript-safe interpretation.
"""
    (REPORT_DIR / "Figure8_quality_audit.md").write_text(quality, encoding="utf-8")

    final_report = [
        "# Phase6D Figure8 scTenifoldKnk assembly report",
        "",
        f"Generated: {now()}",
        "",
        "## Completion status",
        "Completed.",
        "",
        "## Run tiering summary",
        f"Total runs: {len(tier_df)}",
        f"Tier counts: {tier_counts}",
        f"Fallback-parameter runs: {fallback_n}",
        "",
        "## Top Tier1 candidates",
        "celltype | knockout_gene | evidence_score | significant_DRG_n | caveat",
        "--- | --- | --- | --- | ---",
    ]
    for _, row in top_tier1.iterrows():
        final_report.append(
            f"{row['celltype']} | {row['knockout_gene']} | {row['evidence_score']} | {row['significant_drg_n']} | {row['claim_boundary']}"
        )
    final_report.extend(["", "## Top Reactome convergence terms", "term | supporting_runs_n | supporting_celltypes_n | min_fdr", "--- | --- | --- | ---"])
    for _, row in top_pathways.iterrows():
        final_report.append(
            f"{row['term_short']} | {row['supporting_runs_n']} | {row['supporting_celltypes_n']} | {row['min_fdr']}"
        )
    final_report.extend(
        [
            "",
            "## Key outputs",
            str(TIER_DIR / "Figure8_scTenifoldKnk_run_tiering.tsv"),
            str(DRG_DIR / "Figure8_convergent_DRG_gene_summary.tsv"),
            str(PATHWAY_DIR / "Figure8_reactome_pathway_convergence.tsv"),
            str(FIG_DIR / "Figure8_scTenifoldKnk_rough_phase6d.png"),
            "",
            "## Claim boundary",
            "This phase supports only focused virtual knockout predictions and pathway-prioritization hypotheses. It does not prove causality, clinical diagnostic value, spatial localization, or drug efficacy.",
        ]
    )
    (REPORT_DIR / "phase6d_figure8_assembly_report.md").write_text("\n".join(final_report), encoding="utf-8")

    copyable = [
        "【PHASE 6D 可复制汇报】",
        "",
        "1. 完成状态：",
        "Completed.",
        "",
        "2. 项目目录：",
        f"project_root: {PROJECT_ROOT}",
        f"phase6d_output_dir: {PHASE_DIR}",
        "",
        "3. 输入状态：",
        "Phase6B 已完成 40/40 scTenifoldKnk virtual knockout runs。",
        "JAK1 为低内存 fallback run：800 cells + 2000 focused-network genes。",
        "",
        "4. 分层结果：",
        f"Tier counts: {tier_counts}",
        f"Fallback runs: {fallback_n}",
        "",
        "5. 主要输出：",
        f"- {TIER_DIR / 'Figure8_scTenifoldKnk_run_tiering.tsv'}",
        f"- {DRG_DIR / 'Figure8_convergent_DRG_gene_summary.tsv'}",
        f"- {PATHWAY_DIR / 'Figure8_reactome_pathway_convergence.tsv'}",
        f"- {FIG_DIR / 'Figure8_scTenifoldKnk_rough_phase6d.png'}",
        f"- {REPORT_DIR / 'Figure8_interpretation_boundary.md'}",
        "",
        "6. Figure8 是否可进入精修：",
        "YES, with caveat: rough figure needs visual refinement and JAK1 fallback must be explicitly labeled.",
        "",
        "7. 最大风险：",
        "risk | severity | mitigation",
        "JAK1 fallback parameter difference | medium | label as fallback/sensitivity evidence",
        "virtual knockout overclaim | high | use prediction/candidate language only",
        "Reactome redundancy | medium | collapse and show representative pathways",
        "DRG significance does not equal causality | high | require WB/qPCR or perturbation experiments for functional claims",
        "multi-dataset heterogeneity | medium | keep dataset/celltype context visible",
        "",
        "8. 下一阶段建议：",
        "GO_PHASE6E_FIGURE8_REFINEMENT_AND_MANUSCRIPT_SAFE_INTERPRETATION",
        "",
        "9. 结论边界：",
        "本阶段只能说 focused virtual knockout predictions、candidate downstream programs、candidate validation handoff；不能说 causal gene、真实关键细胞、临床诊断标志物、药物靶点或药物疗效已经成立。",
    ]
    (REPORT_DIR / "phase6d_copyable_report.md").write_text("\n".join(copyable), encoding="utf-8")


def copy_to_data_root() -> None:
    if not DATA_ROOT.exists():
        return
    fig_target = DATA_ROOT / "04_figures" / "Phase6D_Figure8"
    source_target = DATA_ROOT / "03_figure_source_data" / "Figure8_Phase6D"
    fig_target.mkdir(parents=True, exist_ok=True)
    source_target.mkdir(parents=True, exist_ok=True)
    for path in FIG_DIR.glob("Figure8_scTenifoldKnk_rough_phase6d.*"):
        shutil.copy2(path, fig_target / path.name)
    for path in SOURCE_DIR.glob("*.tsv"):
        shutil.copy2(path, source_target / path.name)


def main() -> None:
    mkdirs()
    log("START Phase6D Figure8 assembly")
    inputs = load_inputs()
    input_audit(inputs)
    run_summary = inputs["run_summary"]
    all_drg, network = load_drg_tables(run_summary)
    write_tsv(all_drg, DRG_DIR / "Figure8_all_DRG_long_table.tsv")
    write_tsv(network, DRG_DIR / "Figure8_network_gene_universe_long_table.tsv")
    tier_df = build_run_tiering(inputs, all_drg)
    drg_summary, heat_long, per_cell = build_drg_convergence(all_drg, tier_df)
    gene_sets = read_gmt(GMT_PATH)
    ora, pathway_conv = run_reactome_ora(all_drg, network, gene_sets)
    alignment, handoff = build_alignment_tables(tier_df, pathway_conv)
    create_figures(tier_df, drg_summary, heat_long, pathway_conv, alignment, handoff)
    write_reports(tier_df, drg_summary, pathway_conv, handoff)
    copy_to_data_root()
    log("DONE Phase6D Figure8 assembly")


if __name__ == "__main__":
    main()
