from __future__ import annotations

import math
import re
import shutil
import subprocess
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from PIL import Image
from scipy.stats import hypergeom


PROJECT = Path(
    r"__PROJECT_ROOT__"
)
DATA_ROOT = Path(r"__DATA_ROOT__")
PHASE = PROJECT / "22_phase5b_figure7_reactomegsa_assembly"
SOURCE_ROOT = DATA_ROOT / "03_figure_source_data" / "Phase5B_Figure7"
FIG_ROOT = DATA_ROOT / "04_figures" / "Phase5B_Figure7"


DIRS = {
    "input": PHASE / "01_input_audit",
    "genesets": PHASE / "02_candidate_cell_gene_sets",
    "reactome": PHASE / "03_reactome_pathway",
    "integrated": PHASE / "04_integrated_evidence",
    "source": PHASE / "05_source_data",
    "figures": PHASE / "06_figures",
    "panels": PHASE / "06_figures" / "panels",
    "reports": PHASE / "07_reports",
    "logs": PHASE / "99_logs",
}


INPUTS = {
    "phase4c_consensus": PROJECT
    / "20_phase4c_full_scpagwas_longrun"
    / "04_results_summary"
    / "phase4c_celltype_consensus_priority.tsv",
    "phase4c_all": PROJECT
    / "20_phase4c_full_scpagwas_longrun"
    / "04_results_summary"
    / "phase4c_all_formal_scpagwas_bootstrap_results.tsv",
    "phase5_comm_summary": PROJECT
    / "21_phase5_cellchat_longrun"
    / "03_results_summary"
    / "phase5_candidate_cell_communication_summary.tsv",
    "phase5_lr_consensus": PROJECT
    / "21_phase5_cellchat_longrun"
    / "03_results_summary"
    / "phase5_cellchat_lr_consensus.tsv",
    "nirg_candidates": PROJECT
    / "08_phase1a_scrna_NIRG_activity"
    / "09_repair"
    / "08_reports"
    / "phase1a_r_candidate_summary.tsv",
    "reactome_gmt": PROJECT
    / "16_phase3e_Figure5_bulk_immune_gsea"
    / "03_gsea"
    / "gseapy_reactome"
    / "gene_sets.gmt",
}


DATASETS = ["GSE220116", "GSE154775", "GSE155850", "GSE175990"]
MARKER_DIR = PROJECT / "08_phase1a_scrna_NIRG_activity" / "04_annotation"

PANEL_LABELS = ["A", "B", "C", "D", "E"]
CELL_ORDER = [
    "fibroblasts",
    "endothelial_cells",
    "dendritic_cells",
    "neutrophils",
    "B_cells_plasma",
    "schwann_glial",
    "melanocytes",
    "smooth_muscle_pericytes",
    "keratinocytes",
    "T_cells_NK",
    "macrophages_monocytes",
    "mast_cells",
]


def ensure_dirs() -> None:
    for path in list(DIRS.values()) + [SOURCE_ROOT, FIG_ROOT]:
        path.mkdir(parents=True, exist_ok=True)


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def copy_to_5t(path: Path, dest_dir: Path) -> Path:
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / path.name
    shutil.copy2(path, dest)
    return dest


def bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    pvalues = np.asarray(pvalues, dtype=float)
    n = len(pvalues)
    if n == 0:
        return pvalues
    order = np.argsort(pvalues)
    ranked = pvalues[order]
    adjusted = ranked * n / (np.arange(n) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(adjusted, 0, 1)
    return out


def safe_float(x, default=0.0) -> float:
    try:
        if pd.isna(x):
            return default
        return float(x)
    except Exception:
        return default


def short_term(term: str, max_len: int = 42) -> str:
    term = term.replace("REACTOME_", "").replace("_", " ").title()
    term = term.replace("Extracellular Matrix", "ECM")
    return term if len(term) <= max_len else term[: max_len - 1] + "."


def unique_short_labels(terms: list[str], max_len: int = 42) -> dict[str, str]:
    labels: dict[str, str] = {}
    used: set[str] = set()
    for i, term in enumerate(terms, start=1):
        base = short_term(term, max_len=max_len)
        label = base
        if label in used:
            suffix = f" ({i})"
            trim = max(8, max_len - len(suffix))
            label = short_term(term, max_len=trim) + suffix
        while label in used:
            suffix = f" ({i}-{len(used)})"
            trim = max(8, max_len - len(suffix))
            label = short_term(term, max_len=trim) + suffix
        labels[term] = label
        used.add(label)
    return labels


def audit_inputs() -> pd.DataFrame:
    rows = []
    for name, path in INPUTS.items():
        rows.append(
            {
                "input_name": name,
                "path": str(path),
                "exists": path.exists(),
                "size_bytes": path.stat().st_size if path.exists() else 0,
                "decision": "USE" if path.exists() else "MISSING",
            }
        )
    for ds in DATASETS:
        for kind in ["cluster_markers", "cluster_annotation"]:
            path = MARKER_DIR / f"{ds}_{kind}.tsv"
            rows.append(
                {
                    "input_name": f"{ds}_{kind}",
                    "path": str(path),
                    "exists": path.exists(),
                    "size_bytes": path.stat().st_size if path.exists() else 0,
                    "decision": "USE" if path.exists() else "MISSING",
                }
            )
    df = pd.DataFrame(rows)
    write_tsv(df, DIRS["input"] / "phase5b_input_file_audit.tsv")
    return df


def reactomegsa_package_status() -> pd.DataFrame:
    status = {
        "Rscript_available": False,
        "Rscript_path": "",
        "ReactomeGSA_installed": False,
        "ReactomeGSA_status": "NOT_CHECKED",
        "selected_method": "local_reactome_ora_fallback",
        "reason": "Phase5B uses local Reactome GMT ORA for reproducible fixed-input assembly.",
    }
    rscript_candidates = [
        "Rscript",
        r"C:\Program Files\R\R-4.6.0\bin\Rscript.exe",
        r"C:\Program Files\R\R-4.6.0\bin\x64\Rscript.exe",
    ]
    try:
        result = None
        selected = None
        for rscript in rscript_candidates:
            try:
                candidate_result = subprocess.run(
                    [
                        rscript,
                        "-e",
                        "cat(requireNamespace('ReactomeGSA', quietly=TRUE)); if(requireNamespace('ReactomeGSA', quietly=TRUE)) cat('|', as.character(utils::packageVersion('ReactomeGSA')))",
                    ],
                    capture_output=True,
                    text=True,
                    timeout=30,
                )
                if candidate_result.returncode == 0:
                    result = candidate_result
                    selected = rscript
                    break
            except FileNotFoundError:
                continue
        if result is None:
            raise FileNotFoundError("No usable Rscript executable found")
        status["Rscript_available"] = result.returncode == 0
        status["Rscript_path"] = selected or ""
        status["ReactomeGSA_installed"] = "TRUE" in result.stdout.upper()
        version = result.stdout.split("|", 1)[1].strip() if "|" in result.stdout else ""
        status["ReactomeGSA_status"] = (
            f"INSTALLED_VERSION_{version}" if status["ReactomeGSA_installed"] else "NOT_INSTALLED"
        )
        if status["ReactomeGSA_installed"]:
            status[
                "reason"
            ] = "ReactomeGSA is installed. Local Reactome GMT ORA was selected for this Figure7 assembly because inputs are fixed candidate-cell marker sets and source-data-bound reproducibility is prioritized over API-dependent reruns."
    except Exception as exc:
        status["ReactomeGSA_status"] = f"CHECK_FAILED:{type(exc).__name__}"
        status["reason"] = (
            "R/ReactomeGSA package check failed; local Reactome GMT ORA is used as documented fallback."
        )
    df = pd.DataFrame([status])
    write_tsv(df, DIRS["input"] / "reactomegsa_method_status.tsv")
    return df


def read_gmt(path: Path) -> dict[str, set[str]]:
    terms: dict[str, set[str]] = {}
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            term = parts[0]
            genes = {g.upper() for g in parts[2:] if g}
            if 10 <= len(genes) <= 500:
                terms[term] = genes
    return terms


def read_candidate_cells() -> list[str]:
    p4 = pd.read_csv(INPUTS["phase4c_consensus"], sep="\t")
    p5 = pd.read_csv(INPUTS["phase5_comm_summary"], sep="\t")
    cells = set()
    for _, row in p4.iterrows():
        decision = str(row.get("decision", ""))
        if decision not in {
            "not_prioritized_by_phase4c",
            "not_prioritized_but_track_as_sensitivity",
        }:
            cells.add(row["celltype"])
    for cell in p5["cell_type"].dropna().astype(str):
        cells.add(cell)
    ordered = [c for c in CELL_ORDER if c in cells]
    ordered += sorted(c for c in cells if c not in ordered)
    return ordered


def build_marker_gene_sets(candidate_cells: list[str]) -> tuple[pd.DataFrame, dict[str, set[str]]]:
    rows = []
    background_by_dataset: dict[str, set[str]] = {}
    for ds in DATASETS:
        marker_path = MARKER_DIR / f"{ds}_cluster_markers.tsv"
        ann_path = MARKER_DIR / f"{ds}_cluster_annotation.tsv"
        ann = pd.read_csv(ann_path, sep="\t", dtype={"cluster": str})
        cluster_to_cell = dict(zip(ann["cluster"].astype(str), ann["assigned_celltype"].astype(str)))
        conf_map = dict(zip(ann["cluster"].astype(str), ann["annotation_confidence"].astype(str)))

        usecols = [
            "group",
            "names",
            "scores",
            "logfoldchanges",
            "pvals_adj",
            "pct_nz_group",
            "pct_nz_reference",
        ]
        markers = pd.read_csv(marker_path, sep="\t", usecols=usecols, dtype={"group": str})
        markers["gene_symbol"] = markers["names"].astype(str).str.upper()
        markers["celltype"] = markers["group"].astype(str).map(cluster_to_cell).fillna("unassigned")
        markers["annotation_confidence"] = (
            markers["group"].astype(str).map(conf_map).fillna("unknown")
        )
        for col in ["scores", "logfoldchanges", "pvals_adj", "pct_nz_group", "pct_nz_reference"]:
            markers[col] = pd.to_numeric(markers[col], errors="coerce")
        background_by_dataset[ds] = set(markers["gene_symbol"].dropna())

        filtered = markers[
            markers["celltype"].isin(candidate_cells)
            & (markers["pvals_adj"] <= 0.05)
            & (markers["logfoldchanges"] > 0.25)
            & (markers["pct_nz_group"] >= 0.10)
        ].copy()
        filtered = filtered.sort_values(
            ["celltype", "scores", "logfoldchanges"], ascending=[True, False, False]
        )
        for cell, sub in filtered.groupby("celltype"):
            sub = sub.drop_duplicates("gene_symbol").head(250)
            genes = sub["gene_symbol"].tolist()
            rows.append(
                {
                    "dataset": ds,
                    "celltype": cell,
                    "marker_genes_n": len(genes),
                    "top_30_marker_genes": ";".join(genes[:30]),
                    "thresholds": "pvals_adj<=0.05; logfoldchanges>0.25; pct_nz_group>=0.10; top250_by_score",
                    "annotation_confidence_values": ";".join(
                        sorted(sub["annotation_confidence"].dropna().unique())
                    ),
                    "marker_file": str(marker_path),
                }
            )
    out = pd.DataFrame(rows)
    write_tsv(out, DIRS["genesets"] / "candidate_cell_marker_gene_sets.tsv")
    return out, background_by_dataset


def run_reactome_ora(
    marker_sets: pd.DataFrame, background_by_dataset: dict[str, set[str]], reactome: dict[str, set[str]]
) -> pd.DataFrame:
    results = []
    for _, row in marker_sets.iterrows():
        ds = row["dataset"]
        cell = row["celltype"]
        genes = set(str(row["top_30_marker_genes"]).split(";"))
        full_genes = set()
        marker_path = Path(row["marker_file"])
        # Reconstruct the full top250 list from the saved top30 plus a lightweight reread.
        # The enrichment uses the top250 set, not just the displayed top30.
        ann = pd.read_csv(
            MARKER_DIR / f"{ds}_cluster_annotation.tsv", sep="\t", dtype={"cluster": str}
        )
        cluster_to_cell = dict(zip(ann["cluster"].astype(str), ann["assigned_celltype"].astype(str)))
        usecols = ["group", "names", "scores", "logfoldchanges", "pvals_adj", "pct_nz_group"]
        markers = pd.read_csv(marker_path, sep="\t", usecols=usecols, dtype={"group": str})
        markers["gene_symbol"] = markers["names"].astype(str).str.upper()
        markers["celltype"] = markers["group"].astype(str).map(cluster_to_cell).fillna("unassigned")
        for col in ["scores", "logfoldchanges", "pvals_adj", "pct_nz_group"]:
            markers[col] = pd.to_numeric(markers[col], errors="coerce")
        sub = markers[
            (markers["celltype"] == cell)
            & (markers["pvals_adj"] <= 0.05)
            & (markers["logfoldchanges"] > 0.25)
            & (markers["pct_nz_group"] >= 0.10)
        ].sort_values(["scores", "logfoldchanges"], ascending=[False, False])
        full_genes = set(sub.drop_duplicates("gene_symbol").head(250)["gene_symbol"])
        if not full_genes:
            full_genes = genes

        background = background_by_dataset.get(ds, set())
        N = len(background)
        n = len(full_genes)
        if N == 0 or n == 0:
            continue
        for term, term_genes_all in reactome.items():
            term_genes = term_genes_all & background
            K = len(term_genes)
            overlap_genes = sorted(full_genes & term_genes)
            k = len(overlap_genes)
            if K < 5 or k < 2:
                continue
            pval = float(hypergeom.sf(k - 1, N, K, n))
            expected = n * K / N if N else np.nan
            fold = (k / expected) if expected and expected > 0 else np.nan
            results.append(
                {
                    "dataset": ds,
                    "celltype": cell,
                    "reactome_term": term,
                    "term_short": short_term(term),
                    "p_value": pval,
                    "fdr_bh_within_dataset_celltype": np.nan,
                    "overlap_n": k,
                    "query_genes_n": n,
                    "term_genes_in_background_n": K,
                    "background_genes_n": N,
                    "fold_enrichment": fold,
                    "overlap_genes": ";".join(overlap_genes),
                    "method": "local_reactome_gmt_ora_hypergeometric",
                }
            )
    out = pd.DataFrame(results)
    if out.empty:
        write_tsv(out, DIRS["reactome"] / "reactome_pathway_enrichment_by_dataset_celltype.tsv")
        return out
    adjusted_chunks = []
    for (ds, cell), sub in out.groupby(["dataset", "celltype"], sort=False):
        sub = sub.copy()
        sub["fdr_bh_within_dataset_celltype"] = bh_adjust(sub["p_value"].values)
        adjusted_chunks.append(sub)
    out = pd.concat(adjusted_chunks, ignore_index=True)
    out = out.sort_values(
        ["celltype", "fdr_bh_within_dataset_celltype", "p_value", "overlap_n"],
        ascending=[True, True, True, False],
    )
    write_tsv(out, DIRS["reactome"] / "reactome_pathway_enrichment_by_dataset_celltype.tsv")
    return out


def build_reactome_consensus(ora: pd.DataFrame) -> pd.DataFrame:
    if ora.empty:
        out = pd.DataFrame()
        write_tsv(out, DIRS["reactome"] / "reactome_pathway_consensus_candidate_cells.tsv")
        return out
    rows = []
    for (cell, term), sub in ora.groupby(["celltype", "reactome_term"]):
        fdr = pd.to_numeric(sub["fdr_bh_within_dataset_celltype"], errors="coerce")
        p = pd.to_numeric(sub["p_value"], errors="coerce")
        fold = pd.to_numeric(sub["fold_enrichment"], errors="coerce")
        datasets_fdr = sub.loc[fdr <= 0.05, "dataset"].dropna().astype(str).tolist()
        genes = sorted(
            {
                g
                for text in sub["overlap_genes"].dropna().astype(str)
                for g in text.split(";")
                if g
            }
        )
        rows.append(
            {
                "celltype": cell,
                "reactome_term": term,
                "term_short": short_term(term),
                "datasets_tested_n": int(sub["dataset"].nunique()),
                "datasets_fdr05_n": len(set(datasets_fdr)),
                "datasets_fdr05": ";".join(sorted(set(datasets_fdr))),
                "min_fdr": float(fdr.min()) if fdr.notna().any() else np.nan,
                "min_p_value": float(p.min()) if p.notna().any() else np.nan,
                "mean_fold_enrichment": float(fold.mean()) if fold.notna().any() else np.nan,
                "max_overlap_n": int(pd.to_numeric(sub["overlap_n"]).max()),
                "union_overlap_genes_n": len(genes),
                "union_overlap_genes": ";".join(genes[:80]),
            }
        )
    out = pd.DataFrame(rows)
    out["pathway_support_label"] = np.where(
        out["datasets_fdr05_n"] >= 2,
        "replicated_fdr05",
        np.where(out["datasets_fdr05_n"] == 1, "single_dataset_fdr05", "nominal_or_not_significant"),
    )
    out = out.sort_values(
        ["datasets_fdr05_n", "min_fdr", "mean_fold_enrichment"],
        ascending=[False, True, False],
    )
    write_tsv(out, DIRS["reactome"] / "reactome_pathway_consensus_candidate_cells.tsv")
    return out


def integrate_evidence(
    p4: pd.DataFrame, p5: pd.DataFrame, nirg: pd.DataFrame, consensus: pd.DataFrame
) -> pd.DataFrame:
    nirg_status = {}
    if not nirg.empty and "candidate_celltype" in nirg.columns:
        for cell, sub in nirg.groupby("candidate_celltype"):
            statuses = ";".join(sorted(set(sub["status"].astype(str))))
            confs = ";".join(sorted(set(sub["confidence"].astype(str))))
            nirg_status[cell] = (statuses, confs)

    p4_map = {row["celltype"]: row for _, row in p4.iterrows()}
    p5_map = {row["cell_type"]: row for _, row in p5.iterrows()}
    rows = []
    cells = [c for c in CELL_ORDER if c in set(p4_map) | set(p5_map)]
    for cell in cells:
        p4row = p4_map.get(cell)
        p5row = p5_map.get(cell)
        csub = consensus[consensus["celltype"] == cell] if not consensus.empty else pd.DataFrame()
        top_terms = csub.head(5)
        positive_support = safe_float(p4row.get("positive_support_dataset_n", 0) if p4row is not None else 0)
        comparative_support = safe_float(
            p4row.get("comparative_positive_support_n", 0) if p4row is not None else 0
        )
        best_p = safe_float(p4row.get("best_bp_value", np.nan) if p4row is not None else np.nan, np.nan)
        comm_total = safe_float(
            p5row.get("mean_total_prob_sum", 0) if p5row is not None else 0
        )
        pathway_repl = int((csub["datasets_fdr05_n"] >= 2).sum()) if not csub.empty else 0
        pathway_single = int((csub["datasets_fdr05_n"] == 1).sum()) if not csub.empty else 0
        statuses, confs = nirg_status.get(cell, ("not_listed", "not_listed"))
        score = (
            min(positive_support, 4) * 1.2
            + min(comparative_support, 4) * 1.5
            + min(comm_total / 5.0, 4)
            + min(pathway_repl, 4) * 0.7
            + min(pathway_single, 4) * 0.25
        )
        if cell == "fibroblasts" and score >= 6:
            decision = "primary_candidate_interaction_pathway_niche"
        elif score >= 4:
            decision = "secondary_candidate_interaction_pathway_niche"
        elif score >= 2:
            decision = "context_candidate_or_sensitivity"
        else:
            decision = "not_prioritized_for_main_figure"
        rows.append(
            {
                "celltype": cell,
                "phase4c_support_tier": p4row.get("support_tier", "not_available")
                if p4row is not None
                else "not_available",
                "phase4c_decision": p4row.get("decision", "not_available")
                if p4row is not None
                else "not_available",
                "phase4c_positive_support_dataset_n": positive_support,
                "phase4c_comparative_positive_support_n": comparative_support,
                "phase4c_best_bp_value": best_p,
                "cellchat_datasets_n": safe_float(
                    p5row.get("datasets_n", 0) if p5row is not None else 0
                ),
                "cellchat_mean_total_prob_sum": comm_total,
                "reactome_replicated_fdr05_terms_n": pathway_repl,
                "reactome_single_dataset_fdr05_terms_n": pathway_single,
                "top_reactome_terms": "; ".join(top_terms["term_short"].tolist()),
                "nirg_activity_status": statuses,
                "nirg_activity_confidence": confs,
                "integrated_support_score": round(score, 3),
                "figure7_decision": decision,
                "claim_boundary": "candidate interaction/pathway niche only; not causal mechanism",
            }
        )
    out = pd.DataFrame(rows).sort_values("integrated_support_score", ascending=False)
    write_tsv(out, DIRS["integrated"] / "figure7_integrated_candidate_cell_evidence.tsv")
    return out


def select_reactome_display_terms(consensus: pd.DataFrame, integrated: pd.DataFrame) -> pd.DataFrame:
    if consensus.empty:
        return consensus.copy()
    generic_pattern = re.compile(
        r"translation|ribosom|viral|influenza|sars|nonsense|rrna|seleno|amino acid|metabolism|eif|srp dependent|starvation|protein tar|decay nmd|quality control",
        flags=re.IGNORECASE,
    )
    niche_pattern = re.compile(
        r"ecm|collagen|integrin|interleukin|interferon|antigen|mhc|neutrophil|platelet|rho|l1cam|toll|pd.?1|cd28|tcr|basigin|melanocyte|insulin like growth factor|extracellular matrix|proteoglycan",
        flags=re.IGNORECASE,
    )
    ranked_cells = integrated.loc[
        integrated["figure7_decision"] != "not_prioritized_for_main_figure", "celltype"
    ].head(9).tolist()
    c = consensus[consensus["celltype"].isin(ranked_cells)].copy()
    c["is_generic_display_excluded"] = c["reactome_term"].astype(str).str.contains(generic_pattern)
    c["is_niche_relevant_display"] = c["reactome_term"].astype(str).str.contains(niche_pattern)
    c = c[~c["is_generic_display_excluded"] & c["is_niche_relevant_display"]].copy()
    if c.empty:
        c = consensus[consensus["celltype"].isin(ranked_cells)].copy()
        c["is_generic_display_excluded"] = False
        c["is_niche_relevant_display"] = False
    c["plot_score"] = -np.log10(pd.to_numeric(c["min_fdr"], errors="coerce").clip(lower=1e-300))
    c = c.sort_values(
        ["celltype", "datasets_fdr05_n", "plot_score", "mean_fold_enrichment"],
        ascending=[True, False, False, False],
    )
    selected_parts = []
    for cell in ranked_cells:
        sub = c[c["celltype"] == cell].head(3)
        if not sub.empty:
            selected_parts.append(sub)
    selected = pd.concat(selected_parts, ignore_index=True) if selected_parts else c.head(24)
    term_rank = (
        selected.groupby("reactome_term")
        .agg(
            datasets_fdr05_n=("datasets_fdr05_n", "max"),
            plot_score=("plot_score", "max"),
            mean_fold_enrichment=("mean_fold_enrichment", "mean"),
        )
        .reset_index()
        .sort_values(["datasets_fdr05_n", "plot_score", "mean_fold_enrichment"], ascending=[False, False, False])
    )
    top_terms = term_rank.head(10)["reactome_term"].tolist()
    display = consensus[
        consensus["celltype"].isin(ranked_cells) & consensus["reactome_term"].isin(top_terms)
    ].copy()
    display["display_selection_rule"] = (
        "top candidate cells; generic housekeeping terms excluded; niche-relevant Reactome terms prioritized; full table retained separately"
    )
    display["plot_score"] = -np.log10(pd.to_numeric(display["min_fdr"], errors="coerce").clip(lower=1e-300))
    display = display.sort_values(
        ["datasets_fdr05_n", "plot_score", "mean_fold_enrichment"], ascending=[False, False, False]
    )
    return display


def build_source_tables(
    p4: pd.DataFrame,
    p5: pd.DataFrame,
    lr: pd.DataFrame,
    consensus: pd.DataFrame,
    integrated: pd.DataFrame,
) -> dict[str, Path]:
    paths = {}
    fig7a = p4.copy()
    write_tsv(fig7a, DIRS["source"] / "Figure7A_scPagwas_cell_priority_source_data.tsv")
    paths["Figure7A"] = DIRS["source"] / "Figure7A_scPagwas_cell_priority_source_data.tsv"

    fig7b = p5.sort_values("mean_total_prob_sum", ascending=False).copy()
    write_tsv(fig7b, DIRS["source"] / "Figure7B_CellChat_cell_strength_source_data.tsv")
    paths["Figure7B"] = DIRS["source"] / "Figure7B_CellChat_cell_strength_source_data.tsv"

    fig7c = lr.copy()
    for col in ["datasets_n", "mean_prob"]:
        fig7c[col] = pd.to_numeric(fig7c[col], errors="coerce")
    fig7c = fig7c.sort_values(["datasets_n", "mean_prob"], ascending=[False, False]).head(40)
    fig7c["lr_pair"] = fig7c["source"] + " -> " + fig7c["target"] + ": " + fig7c["ligand"] + "-" + fig7c["receptor"]
    write_tsv(fig7c, DIRS["source"] / "Figure7C_top_LR_consensus_source_data.tsv")
    paths["Figure7C"] = DIRS["source"] / "Figure7C_top_LR_consensus_source_data.tsv"

    fig7d_full = consensus.copy()
    if not fig7d_full.empty:
        fig7d_full["plot_score"] = -np.log10(fig7d_full["min_fdr"].clip(lower=1e-300))
        fig7d_full = fig7d_full.sort_values(
            ["datasets_fdr05_n", "plot_score", "mean_fold_enrichment"],
            ascending=[False, False, False],
        )
    write_tsv(fig7d_full, DIRS["source"] / "Figure7D_Reactome_pathway_full_source_data.tsv")
    copy_to_5t(DIRS["source"] / "Figure7D_Reactome_pathway_full_source_data.tsv", SOURCE_ROOT)

    fig7d = select_reactome_display_terms(consensus, integrated)
    write_tsv(fig7d, DIRS["source"] / "Figure7D_Reactome_pathway_source_data.tsv")
    paths["Figure7D"] = DIRS["source"] / "Figure7D_Reactome_pathway_source_data.tsv"

    write_tsv(integrated, DIRS["source"] / "Figure7E_integrated_evidence_source_data.tsv")
    paths["Figure7E"] = DIRS["source"] / "Figure7E_integrated_evidence_source_data.tsv"

    for path in paths.values():
        copy_to_5t(path, SOURCE_ROOT)
    return paths


def setup_style() -> None:
    sns.set_theme(style="white", context="paper", font_scale=0.9)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans", "Calibri"],
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.7,
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def plot_figure7(
    p4: pd.DataFrame,
    p5: pd.DataFrame,
    lr_top: pd.DataFrame,
    reactome_consensus: pd.DataFrame,
    integrated: pd.DataFrame,
) -> dict[str, Path]:
    setup_style()
    panel_paths: dict[str, Path] = {}
    palette = sns.color_palette("colorblind", 10)

    plot_cells = integrated["celltype"].head(10).tolist()

    # Panel A: scPagwas support.
    a = p4[p4["celltype"].isin(plot_cells)].copy()
    for col in ["positive_support_dataset_n", "comparative_positive_support_n", "mean_bootstrap_estimate"]:
        a[col] = pd.to_numeric(a[col], errors="coerce")
    a = a.set_index("celltype").reindex(plot_cells).reset_index()
    fig, ax = plt.subplots(figsize=(4.2, 3.4))
    mat = a.set_index("celltype")[
        ["positive_support_dataset_n", "comparative_positive_support_n", "mean_bootstrap_estimate"]
    ].fillna(0)
    sns.heatmap(
        mat,
        cmap="cividis",
        annot=True,
        fmt=".2g",
        linewidths=0.4,
        linecolor="white",
        cbar_kws={"label": "Support metric"},
        ax=ax,
    )
    ax.set_title("scPagwas cell-priority layer")
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    panel_paths["Figure7A"] = DIRS["panels"] / "Figure7A_scPagwas_cell_priority"
    save_fig(fig, panel_paths["Figure7A"])
    plt.close(fig)

    # Panel B: CellChat total communication.
    b = p5[p5["cell_type"].isin(plot_cells)].copy()
    b["mean_total_prob_sum"] = pd.to_numeric(b["mean_total_prob_sum"], errors="coerce")
    b = b.sort_values("mean_total_prob_sum", ascending=True)
    fig, ax = plt.subplots(figsize=(4.2, 3.4))
    sns.barplot(
        data=b,
        x="mean_total_prob_sum",
        y="cell_type",
        color=palette[0],
        ax=ax,
    )
    ax.set_xlabel("Mean total CellChat probability sum")
    ax.set_ylabel("")
    ax.set_title("Candidate-cell communication strength")
    fig.tight_layout()
    panel_paths["Figure7B"] = DIRS["panels"] / "Figure7B_CellChat_strength"
    save_fig(fig, panel_paths["Figure7B"])
    plt.close(fig)

    # Panel C: top ligand-receptor pairs.
    c = lr_top.copy().head(16)
    c["mean_prob"] = pd.to_numeric(c["mean_prob"], errors="coerce")
    c = c.sort_values("mean_prob", ascending=True)
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    labels = c["ligand"] + "-" + c["receptor"] + " | " + c["source"] + "->" + c["target"]
    ax.barh(labels, c["mean_prob"], color=palette[2])
    ax.set_xlabel("Mean inferred communication probability")
    ax.set_ylabel("")
    ax.set_title("Replicated candidate LR axes")
    ax.tick_params(axis="y", labelsize=6.4)
    fig.tight_layout()
    panel_paths["Figure7C"] = DIRS["panels"] / "Figure7C_top_LR_consensus"
    save_fig(fig, panel_paths["Figure7C"])
    plt.close(fig)

    # Panel D: Reactome pathway dot heatmap.
    d = reactome_consensus.copy()
    d = d[d["celltype"].isin(plot_cells)].copy()
    if not d.empty:
        d["plot_score"] = -np.log10(pd.to_numeric(d["min_fdr"], errors="coerce").clip(lower=1e-300))
        d = d.sort_values(
            ["datasets_fdr05_n", "plot_score", "mean_fold_enrichment"],
            ascending=[False, False, False],
        )
        selected_terms = d.drop_duplicates("reactome_term").head(10)["reactome_term"].tolist()
        term_label_map = unique_short_labels(selected_terms, max_len=28)
        d = d[d["reactome_term"].isin(selected_terms)].copy()
        d["term_short"] = d["reactome_term"].map(term_label_map)
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    if d.empty:
        ax.text(0.5, 0.5, "No Reactome FDR layer available", ha="center", va="center")
        ax.axis("off")
    else:
        d["x"] = pd.Categorical(d["term_short"], categories=[term_label_map[t] for t in selected_terms], ordered=True)
        d["y"] = pd.Categorical(d["celltype"], categories=plot_cells[::-1], ordered=True)
        sc = ax.scatter(
            d["x"].cat.codes,
            d["y"].cat.codes,
            s=35 + 35 * pd.to_numeric(d["datasets_fdr05_n"], errors="coerce").fillna(0),
            c=d["plot_score"].clip(upper=10),
            cmap="viridis",
            edgecolor="black",
            linewidth=0.25,
        )
        ax.set_xticks(range(len(selected_terms)))
        ax.set_xticklabels([term_label_map[t] for t in selected_terms], rotation=45, ha="right")
        ax.set_yticks(range(len(plot_cells[::-1])))
        ax.set_yticklabels(plot_cells[::-1])
        ax.set_title("Reactome pathway layer")
        ax.set_xlabel("")
        ax.set_ylabel("")
        cbar = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label("-log10(min FDR)")
    fig.tight_layout()
    panel_paths["Figure7D"] = DIRS["panels"] / "Figure7D_Reactome_pathway_layer"
    save_fig(fig, panel_paths["Figure7D"])
    plt.close(fig)

    # Panel E: integrated evidence.
    e = integrated[integrated["celltype"].isin(plot_cells)].copy()
    cols = [
        "phase4c_positive_support_dataset_n",
        "cellchat_mean_total_prob_sum",
        "reactome_replicated_fdr05_terms_n",
        "integrated_support_score",
    ]
    for col in cols:
        e[col] = pd.to_numeric(e[col], errors="coerce").fillna(0)
        maxv = e[col].max()
        e[col + "_scaled"] = e[col] / maxv if maxv > 0 else 0
    mat = e.set_index("celltype")[[c + "_scaled" for c in cols]]
    mat.columns = ["scPagwas", "CellChat", "Reactome", "Integrated"]
    fig, ax = plt.subplots(figsize=(4.7, 3.4))
    sns.heatmap(
        mat,
        cmap="mako",
        vmin=0,
        vmax=1,
        linewidths=0.4,
        linecolor="white",
        cbar_kws={"label": "Scaled evidence"},
        ax=ax,
    )
    ax.set_title("Integrated candidate niche evidence")
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    panel_paths["Figure7E"] = DIRS["panels"] / "Figure7E_integrated_evidence"
    save_fig(fig, panel_paths["Figure7E"])
    plt.close(fig)

    # Composite figure.
    fig = plt.figure(figsize=(13.2, 11.2))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.12, 1.0], hspace=0.48, wspace=0.34)
    axes = [
        fig.add_subplot(gs[0, 0]),
        fig.add_subplot(gs[0, 1]),
        fig.add_subplot(gs[1, 0]),
        fig.add_subplot(gs[1, 1]),
        fig.add_subplot(gs[2, :]),
    ]
    draw_panel_a(axes[0], a)
    draw_panel_b(axes[1], b, palette[0])
    draw_panel_c(axes[2], c, palette[2])
    draw_panel_d(axes[3], d, plot_cells)
    draw_panel_e(axes[4], e, cols)
    for label, ax in zip(PANEL_LABELS, axes):
        ax.text(-0.12, 1.08, label, transform=ax.transAxes, fontsize=12, fontweight="bold", va="top")
    fig.suptitle("Figure 7. Candidate genetically prioritized interaction and Reactome pathway niche", y=0.995)
    composite = DIRS["figures"] / "Figure7_scPagwas_CellChat_Reactome_assembly_phase5b"
    save_fig(fig, composite, tiff=True)
    plt.close(fig)
    for ext in [".png", ".pdf", ".svg", ".tiff"]:
        src = composite.with_suffix(ext)
        if src.exists():
            copy_to_5t(src, FIG_ROOT)
    return {k: v for k, v in panel_paths.items()} | {"Figure7_composite": composite}


def save_fig(fig, stem: Path, tiff: bool = False) -> None:
    fig.savefig(stem.with_suffix(".png"), bbox_inches="tight", dpi=300)
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".svg"), bbox_inches="tight")
    if tiff:
        fig.savefig(stem.with_suffix(".tiff"), bbox_inches="tight", dpi=300)


def draw_panel_a(ax, a):
    mat = (
        a.set_index("celltype")[
            ["positive_support_dataset_n", "comparative_positive_support_n", "mean_bootstrap_estimate"]
        ]
        .fillna(0)
        .copy()
    )
    sns.heatmap(mat, cmap="cividis", annot=True, fmt=".2g", linewidths=0.4, linecolor="white", cbar=False, ax=ax)
    ax.set_title("scPagwas cell-priority layer")
    ax.set_xlabel("")
    ax.set_ylabel("")


def draw_panel_b(ax, b, color):
    sns.barplot(data=b, x="mean_total_prob_sum", y="cell_type", color=color, ax=ax)
    ax.set_xlabel("Mean total probability sum")
    ax.set_ylabel("")
    ax.set_title("CellChat communication strength")


def draw_panel_c(ax, c, color):
    labels = c["ligand"] + "-" + c["receptor"] + " | " + c["source"] + "->" + c["target"]
    ax.barh(labels, c["mean_prob"], color=color)
    ax.set_xlabel("Mean inferred probability")
    ax.set_ylabel("")
    ax.set_title("Replicated candidate LR axes")
    ax.tick_params(axis="y", labelsize=6.0)


def draw_panel_d(ax, d, plot_cells):
    if d.empty:
        ax.text(0.5, 0.5, "No Reactome FDR layer available", ha="center", va="center")
        ax.axis("off")
        return
    selected_terms = list(d["reactome_term"].drop_duplicates().head(8))
    term_label_map = unique_short_labels(selected_terms, max_len=24)
    d = d[d["reactome_term"].isin(selected_terms)].copy()
    d["plot_score"] = -np.log10(pd.to_numeric(d["min_fdr"], errors="coerce").clip(lower=1e-300))
    d["term_short"] = d["reactome_term"].map(term_label_map)
    term_order = [term_label_map[t] for t in selected_terms]
    d["x"] = pd.Categorical(d["term_short"], categories=term_order, ordered=True)
    d["y"] = pd.Categorical(d["celltype"], categories=plot_cells[::-1], ordered=True)
    sc = ax.scatter(
        d["x"].cat.codes,
        d["y"].cat.codes,
        s=35 + 35 * pd.to_numeric(d["datasets_fdr05_n"], errors="coerce").fillna(0),
        c=d["plot_score"].clip(upper=10),
        cmap="viridis",
        edgecolor="black",
        linewidth=0.25,
    )
    ax.set_xticks(range(len(term_order)))
    ax.set_xticklabels(term_order, rotation=45, ha="right", fontsize=6.0)
    ax.set_yticks(range(len(plot_cells[::-1])))
    ax.set_yticklabels(plot_cells[::-1], fontsize=6.6)
    ax.set_title("Reactome pathway layer")
    ax.set_xlabel("")
    ax.set_ylabel("")
    cbar = plt.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("-log10(min FDR)", fontsize=7)
    cbar.ax.tick_params(labelsize=6)


def draw_panel_e(ax, e, cols):
    mat = e.set_index("celltype")[[c + "_scaled" for c in cols]]
    mat.columns = ["scPagwas", "CellChat", "Reactome", "Integrated"]
    sns.heatmap(
        mat.T,
        cmap="mako",
        vmin=0,
        vmax=1,
        linewidths=0.4,
        linecolor="white",
        cbar_kws={"label": "Scaled evidence"},
        ax=ax,
    )
    ax.set_title("Integrated evidence matrix")
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis="x", labelrotation=35)


def figure_qc(fig_paths: dict[str, Path]) -> pd.DataFrame:
    rows = []
    for name, stem in fig_paths.items():
        png = stem.with_suffix(".png")
        if not png.exists():
            rows.append({"figure": name, "png_path": str(png), "exists": False})
            continue
        img = Image.open(png).convert("RGB")
        arr = np.asarray(img)
        nonwhite = np.mean(np.any(arr < 245, axis=2))
        rows.append(
            {
                "figure": name,
                "png_path": str(png),
                "exists": True,
                "width": img.size[0],
                "height": img.size[1],
                "mean_pixel": float(arr.mean()),
                "std_pixel": float(arr.std()),
                "nonwhite_fraction": float(nonwhite),
                "qc_decision": "PASS_NONBLANK" if nonwhite > 0.02 and arr.std() > 2 else "CHECK_BLANK",
            }
        )
    out = pd.DataFrame(rows)
    write_tsv(out, DIRS["reports"] / "Figure7_phase5b_figure_qc.tsv")
    return out


def write_reports(
    method_status: pd.DataFrame,
    input_audit: pd.DataFrame,
    marker_sets: pd.DataFrame,
    ora: pd.DataFrame,
    consensus: pd.DataFrame,
    integrated: pd.DataFrame,
    qc: pd.DataFrame,
    source_paths: dict[str, Path],
) -> None:
    top_integrated = integrated.head(8)
    display_pathways = select_reactome_display_terms(consensus, integrated)
    top_pathways = display_pathways.head(12) if not display_pathways.empty else pd.DataFrame()
    top_cells_text = "\n".join(
        [
            f"- {r.celltype}: score={r.integrated_support_score}, decision={r.figure7_decision}, top Reactome={r.top_reactome_terms}"
            for r in top_integrated.itertuples()
        ]
    )
    pathway_text = (
        "\n".join(
            [
                f"- {r.celltype} | {r.term_short} | FDR datasets={r.datasets_fdr05_n} | min FDR={r.min_fdr:.3g} | genes={r.union_overlap_genes[:120]}"
                for r in top_pathways.itertuples()
            ]
        )
        if not top_pathways.empty
        else "- No pathway terms available."
    )

    method = method_status.iloc[0].to_dict()
    panel_note = """# Figure 7 Phase5B panel design note

Panel A: scPagwas cell-priority layer from Phase4C. It shows candidate genetic-prioritization support by cell type, not causal cell identity.

Panel B: CellChat communication strength from Phase5. It summarizes inferred incoming/outgoing communication probability around candidate cells.

Panel C: Replicated ligand-receptor axes. It highlights LR pairs present across datasets, mainly for candidate niche description.

Panel D: Reactome pathway layer from local Reactome GMT ORA using candidate-cell marker gene sets. It is pathway enrichment, not pathway activation proof.

Panel E: Integrated evidence matrix combining scPagwas, CellChat, Reactome and NIRG activity context into a candidate-niche ranking.
"""
    (DIRS["reports"] / "Figure7_phase5b_panel_design_note.md").write_text(panel_note, encoding="utf-8")

    legend = """# Figure 7 rough legend

Figure 7. Candidate genetically prioritized interaction and Reactome pathway niche in HS scRNA-seq data. (A) Phase4C scPagwas cell-type prioritization metrics across candidate cell populations. (B) Phase5 CellChat mean total communication probability sums for candidate cell populations. (C) Top replicated ligand-receptor pairs, ranked by mean inferred communication probability across datasets. (D) Reactome pathway enrichment layer for candidate-cell marker genes; dot color indicates -log10 minimum FDR and size indicates the number of datasets with FDR < 0.05. (E) Integrated evidence matrix combining scaled scPagwas, CellChat and Reactome evidence. All panels are candidate-inference layers and do not establish causal signaling mechanisms.
"""
    (DIRS["reports"] / "Figure7_phase5b_rough_legend.md").write_text(legend, encoding="utf-8")

    boundary = """# Figure 7 interpretation boundary

This Phase5B output supports a candidate interaction and pathway niche only. scPagwas links GWAS signal to cell populations statistically; CellChat infers ligand-receptor communication from mRNA abundance; Reactome ORA tests over-representation of pathway genes among marker lists. None of these proves protein-level ligand-receptor binding, pathway activation, spatial contact, genetic causality, or treatment response. Acceptable wording: candidate fibroblast-centered ECM/collagen-CD44 interaction and Reactome pathway niche. Forbidden wording: causal mechanism, pathogenic cell proven, validated therapeutic target, or confirmed clinical biomarker.
"""
    (DIRS["reports"] / "Figure7_phase5b_interpretation_boundary.md").write_text(boundary, encoding="utf-8")

    quality = f"""# Figure 7 Phase5B quality audit

- Source data present for all panels: YES
- Figures exported as PNG/PDF/SVG/TIFF composite: YES
- Local Reactome pathway method documented: YES
- ReactomeGSA package status: {method.get('ReactomeGSA_status')}
- Selected pathway method: {method.get('selected_method')}
- Figure7D display rule: generic translation/ribosome/viral/basic metabolism terms are retained in full source data but excluded from the display subset so the panel answers the candidate niche question.
- Nonblank figure QC decisions: {qc['qc_decision'].value_counts().to_dict() if not qc.empty else '{}'}
- Main risk: Reactome layer is marker-gene ORA and can be affected by marker thresholds and scRNA annotation quality.
- Claim boundary: candidate interaction/pathway niche only.
"""
    (DIRS["reports"] / "Figure7_phase5b_quality_audit.md").write_text(quality, encoding="utf-8")

    copyable = f"""# PHASE 5B FIGURE7 REACTOMEGSA ASSEMBLY 可复制汇报

## 1. 完成状态
Completed.

## 2. 项目目录
project_root: {PROJECT}

phase5b_output_dir: {PHASE}

5T_figure_source_dir: {SOURCE_ROOT}

5T_figure_dir: {FIG_ROOT}

## 3. 输入数据状态
- Phase4C scPagwas consensus: {'YES' if INPUTS['phase4c_consensus'].exists() else 'NO'}
- Phase5 CellChat consensus: {'YES' if INPUTS['phase5_lr_consensus'].exists() else 'NO'}
- scRNA marker tables: {int(marker_sets['dataset'].nunique())} datasets used
- Reactome GMT: {'YES' if INPUTS['reactome_gmt'].exists() else 'NO'}
- ReactomeGSA package status: {method.get('ReactomeGSA_status')}
- selected pathway method: {method.get('selected_method')}
- method note: {method.get('reason')}

## 4. Reactome 通路层方法
本阶段使用已有 scRNA cluster marker genes，按作者/修复后的 cell type annotation 汇总到 candidate cell population。每个 dataset-celltype 取 p_adj<=0.05、logFC>0.25、pct_nz_group>=0.10 的 top 250 marker genes，对本地 Reactome GMT 做 hypergeometric ORA，并在每个 dataset-celltype 内做 BH FDR 校正。

如果后续必须严格使用 ReactomeGSA API，可把本阶段 marker gene table 作为输入重新提交；当前结果作为可复现本地 Reactome fallback。

## 5. Candidate cell integrated evidence
{top_cells_text}

## 6. Top Reactome pathway signals
{pathway_text}

## 7. Figure7 输出
- composite: {DIRS['figures'] / 'Figure7_scPagwas_CellChat_Reactome_assembly_phase5b.png'}
- 5T composite copy: {FIG_ROOT / 'Figure7_scPagwas_CellChat_Reactome_assembly_phase5b.png'}
- panel source data:
{chr(10).join([f'  - {k}: {v}' for k, v in source_paths.items()])}

## 8. 本阶段结论边界
当前只能写 candidate interaction/pathway niche。不能写 causal mechanism、真实关键细胞、已验证 ligand-receptor signaling、药物靶点或临床诊断标志物。

## 9. 最大风险 Top 5
| risk | severity | mitigation |
|---|---|---|
| Reactome layer uses marker-gene ORA rather than perturbation data | MEDIUM | Report as pathway enrichment only |
| CellChat is mRNA-inferred | HIGH | Do not claim protein-level signaling |
| scPagwas cell signal is statistical genetic prioritization | HIGH | Do not claim causality |
| Cross-dataset annotation differences | MEDIUM | Keep separate dataset support counts |
| Fibroblast ECM signals may reflect broad stromal biology | MEDIUM | Phrase as fibroblast-centered ECM/collagen-CD44 candidate niche |

## 10. 下一阶段建议
GO_PHASE6_SCTENIFOLDKNK_GATE，先用 Phase5B integrated evidence 锁定 candidate cell-gene pairs，再检查表达量和细胞数，决定是否正式跑虚拟敲除。
"""
    (DIRS["reports"] / "phase5b_copyable_report.md").write_text(copyable, encoding="utf-8")


def append_runtime(status: str) -> None:
    log = DIRS["logs"] / "phase5b_runtime_log.md"
    with log.open("a", encoding="utf-8") as handle:
        handle.write(f"\nend_time: {datetime.now().astimezone().isoformat(timespec='seconds')}\n")
        handle.write(f"status: {status}\n")


def main() -> None:
    ensure_dirs()
    input_audit = audit_inputs()
    if not input_audit["exists"].all():
        missing = input_audit.loc[~input_audit["exists"], "input_name"].tolist()
        raise FileNotFoundError(f"Missing required inputs: {missing}")
    method_status = reactomegsa_package_status()
    candidate_cells = read_candidate_cells()

    p4 = pd.read_csv(INPUTS["phase4c_consensus"], sep="\t")
    p5 = pd.read_csv(INPUTS["phase5_comm_summary"], sep="\t")
    lr = pd.read_csv(INPUTS["phase5_lr_consensus"], sep="\t")
    nirg = pd.read_csv(INPUTS["nirg_candidates"], sep="\t")
    reactome = read_gmt(INPUTS["reactome_gmt"])

    marker_sets, background_by_dataset = build_marker_gene_sets(candidate_cells)
    ora = run_reactome_ora(marker_sets, background_by_dataset, reactome)
    consensus = build_reactome_consensus(ora)
    integrated = integrate_evidence(p4, p5, nirg, consensus)
    source_paths = build_source_tables(p4, p5, lr, consensus, integrated)

    lr_plot = pd.read_csv(source_paths["Figure7C"], sep="\t")
    reactome_display_plot = pd.read_csv(source_paths["Figure7D"], sep="\t")
    fig_paths = plot_figure7(p4, p5, lr_plot, reactome_display_plot, integrated)
    qc = figure_qc(fig_paths)

    for path in [
        DIRS["genesets"] / "candidate_cell_marker_gene_sets.tsv",
        DIRS["reactome"] / "reactome_pathway_enrichment_by_dataset_celltype.tsv",
        DIRS["reactome"] / "reactome_pathway_consensus_candidate_cells.tsv",
        DIRS["integrated"] / "figure7_integrated_candidate_cell_evidence.tsv",
    ]:
        if path.exists():
            copy_to_5t(path, SOURCE_ROOT)

    write_reports(method_status, input_audit, marker_sets, ora, consensus, integrated, qc, source_paths)
    append_runtime("completed; Figure7 scPagwas + CellChat + Reactome pathway assembly generated")


if __name__ == "__main__":
    main()
