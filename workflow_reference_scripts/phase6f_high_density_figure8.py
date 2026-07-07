from __future__ import annotations

import math
import shutil
from datetime import datetime
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize, TwoSlopeNorm


PROJECT_ROOT = Path(__file__).resolve().parents[2]
PHASE_DIR = PROJECT_ROOT / "29_phase6f_figure8_high_density_redesign"
PHASE6D_DIR = PROJECT_ROOT / "28_phase6d_figure8_sctenifoldknk_assembly"
DATA_ROOT = Path("__DATA_ROOT__")

INPUT_AUDIT_DIR = PHASE_DIR / "01_input_audit"
DISPLAY_DIR = PHASE_DIR / "02_display_source_data"
NETWORK_DIR = PHASE_DIR / "03_network_tables"
FIG_DIR = PHASE_DIR / "04_figures"
PANEL_DIR = FIG_DIR / "panels"
REPORT_DIR = PHASE_DIR / "05_reports"
LOG_DIR = PHASE_DIR / "99_logs"

SOURCE_DIR = PHASE6D_DIR / "05_source_data"
DRG_LONG_PATH = PHASE6D_DIR / "03_drg_convergence" / "Figure8_all_DRG_long_table.tsv"
ORA_BY_RUN_PATH = PHASE6D_DIR / "04_pathway_convergence" / "Figure8_reactome_ORA_by_run.tsv"

CELLTYPE_COLORS = {
    "fibroblasts": "#0072B2",
    "smooth_muscle_pericytes": "#009E73",
    "endothelial_cells": "#56B4E9",
    "dendritic_cells": "#CC79A7",
    "B_cells_plasma": "#E69F00",
    "neutrophils": "#D55E00",
    "melanocytes": "#8A8A8A",
}
TIER_COLORS = {
    "Tier1_main": "#0072B2",
    "Tier2_supplement": "#E69F00",
    "Archive_only": "#8A8A8A",
}
NODE_COLORS = {
    "context": "#0072B2",
    "drg": "#D55E00",
    "pathway": "#009E73",
}


def now() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def mkdirs() -> None:
    for path in [INPUT_AUDIT_DIR, DISPLAY_DIR, NETWORK_DIR, FIG_DIR, PANEL_DIR, REPORT_DIR, LOG_DIR]:
        path.mkdir(parents=True, exist_ok=True)


def log(message: str) -> None:
    with (LOG_DIR / "phase6f_runtime_log.md").open("a", encoding="utf-8") as handle:
        handle.write(f"{now()} | {message}\n")


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def to_num(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def label_celltype(celltype: str) -> str:
    mapping = {
        "fibroblasts": "Fibroblast",
        "smooth_muscle_pericytes": "SM/pericyte",
        "endothelial_cells": "Endothelial",
        "dendritic_cells": "Dendritic",
        "B_cells_plasma": "B/plasma",
        "neutrophils": "Neutrophil",
        "melanocytes": "Melanocyte",
    }
    return mapping.get(celltype, celltype.replace("_", " ").title())


def label_context(celltype: str, gene: str) -> str:
    return f"{label_celltype(celltype)} | {gene}"


def short_term(term: str, max_len: int = 34) -> str:
    clean = str(term).replace("REACTOME_", "").replace("_", " ").title()
    if len(clean) <= max_len:
        return clean
    return clean[: max_len - 3].rstrip() + "..."


def apply_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
            "font.size": 7,
            "axes.labelsize": 7.5,
            "axes.titlesize": 8.5,
            "xtick.labelsize": 6,
            "ytick.labelsize": 6,
            "legend.fontsize": 6,
            "figure.dpi": 170,
            "savefig.dpi": 450,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.55,
            "xtick.major.width": 0.45,
            "ytick.major.width": 0.45,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def add_panel_label(ax: plt.Axes, letter: str) -> None:
    ax.text(-0.12, 1.08, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="top")


def save_fig(fig: plt.Figure, stem: str, panel: bool = False) -> None:
    out_dir = PANEL_DIR if panel else FIG_DIR
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(out_dir / f"{stem}.{ext}", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def load_inputs() -> dict[str, pd.DataFrame]:
    paths = {
        "tier": SOURCE_DIR / "Figure8C_tiering_source_data.tsv",
        "drg_summary": SOURCE_DIR / "Figure8D_convergent_DRG_source_data.tsv",
        "heat": SOURCE_DIR / "Figure8D_heatmap_source_data.tsv",
        "pathway": SOURCE_DIR / "Figure8E_pathway_convergence_source_data.tsv",
        "alignment": SOURCE_DIR / "Figure8F_Figure7_alignment_source_data.tsv",
        "handoff": SOURCE_DIR / "Figure8H_validation_handoff_source_data.tsv",
        "drg_long": DRG_LONG_PATH,
        "ora_by_run": ORA_BY_RUN_PATH,
    }
    audit_rows = []
    for name, path in paths.items():
        audit_rows.append(
            {
                "input": name,
                "path": str(path),
                "exists": str(path.exists()),
                "size_bytes": path.stat().st_size if path.exists() else "",
                "decision": "USE" if path.exists() else "MISSING",
            }
        )
    write_tsv(pd.DataFrame(audit_rows), INPUT_AUDIT_DIR / "phase6f_input_audit.tsv")
    return {name: read_tsv(path) for name, path in paths.items()}


def prepare_data(data: dict[str, pd.DataFrame]) -> dict[str, pd.DataFrame]:
    tier = data["tier"].copy()
    for col in ["evidence_score", "significant_drg_n", "cells_used", "max_network_genes"]:
        tier[col] = to_num(tier[col])
    tier["context"] = [label_context(c, g) for c, g in zip(tier["celltype"], tier["knockout_gene"])]
    tier["context_key"] = tier["celltype"] + "|" + tier["knockout_gene"]

    drg_long = data["drg_long"].copy()
    for col in ["Z", "p.value", "p.adj", "distance", "FC"]:
        drg_long[col] = to_num(drg_long[col])
    drg_long["gene"] = drg_long["gene"].str.upper()
    drg_long["context"] = [label_context(c, g) for c, g in zip(drg_long["celltype"], drg_long["knockout_gene"])]
    drg_long["context_key"] = drg_long["celltype"] + "|" + drg_long["knockout_gene"]
    drg_long["minus_log10_p"] = drg_long["p.value"].clip(lower=1e-300).apply(lambda x: -math.log10(float(x)))
    drg_long["significant"] = drg_long["p.value"] < 0.05

    ora = data["ora_by_run"].copy()
    for col in ["fold_enrichment", "p_value", "fdr_bh_within_run", "overlap_n"]:
        ora[col] = to_num(ora[col])
    ora["context"] = [label_context(c, g) for c, g in zip(ora["celltype"], ora["knockout_gene"])]
    ora["context_key"] = ora["celltype"] + "|" + ora["knockout_gene"]
    ora["minus_log10_fdr"] = ora["fdr_bh_within_run"].clip(lower=1e-300).apply(lambda x: -math.log10(float(x)))

    pathway = data["pathway"].copy()
    for col in ["supporting_runs_n", "supporting_celltypes_n", "min_fdr", "mean_fold_enrichment", "max_overlap_n"]:
        pathway[col] = to_num(pathway[col])
    pathway["term_display"] = pathway["term_short"].apply(short_term)
    pathway["minus_log10_fdr"] = pathway["min_fdr"].clip(lower=1e-300).apply(lambda x: -math.log10(float(x)))

    drg_summary = data["drg_summary"].copy()
    for col in ["supporting_runs_n", "supporting_celltypes_n", "mean_abs_z", "max_abs_z", "min_p_value", "convergence_score"]:
        drg_summary[col] = to_num(drg_summary[col])

    heat = data["heat"].copy()
    heat["mean_Z"] = to_num(heat["mean_Z"])
    if heat["celltype_knockout"].str.contains(r"\|", regex=True).any():
        heat[["celltype", "knockout_gene"]] = heat["celltype_knockout"].str.split("|", n=1, expand=True)
    else:
        heat[["celltype", "knockout_gene"]] = heat["celltype_knockout"].str.rsplit("_", n=1, expand=True)
    heat["context"] = [label_context(c, g) for c, g in zip(heat["celltype"], heat["knockout_gene"])]
    heat["context_key"] = heat["celltype"] + "|" + heat["knockout_gene"]

    alignment = data["alignment"].copy()
    for col in ["completed_runs_n", "tier1_runs_n", "tier2_runs_n", "max_evidence_score", "total_sig_drg_n"]:
        alignment[col] = to_num(alignment[col])
    alignment["cell_label"] = alignment["celltype"].apply(label_celltype)

    handoff = data["handoff"].copy()
    for col in ["evidence_score", "significant_drg_n"]:
        handoff[col] = to_num(handoff[col])
    handoff["context"] = [label_context(c, g) for c, g in zip(handoff["celltype"], handoff["knockout_gene"])]

    data.update(
        {
            "tier": tier,
            "drg_long": drg_long,
            "ora_by_run": ora,
            "pathway": pathway,
            "drg_summary": drg_summary,
            "heat": heat,
            "alignment": alignment,
            "handoff": handoff,
        }
    )
    return data


def top_contexts(tier: pd.DataFrame, n: int = 12) -> pd.DataFrame:
    return tier.sort_values(["evidence_score", "significant_drg_n"], ascending=False).head(n).copy()


def plot_panel_a(ax: plt.Axes, data: dict[str, pd.DataFrame], letter: str = "A") -> None:
    tier = data["tier"]
    drg = data["drg_long"]
    pathway = data["pathway"]
    handoff = data["handoff"]
    summary = pd.DataFrame(
        [
            {"layer": "40 virtual KO contexts", "detail": f"{tier['celltype'].nunique()} cell populations, {tier['knockout_gene'].nunique()} genes"},
            {"layer": "Predicted DRGs", "detail": f"{int(drg['significant'].sum()):,} significant gene-context pairs"},
            {"layer": "Convergent modules", "detail": f"{len(data['drg_summary'])} recurrent DRGs, {len(pathway)} pathway records shown"},
            {"layer": "Experimental handoff", "detail": f"{len(handoff)} qPCR/WB-prioritized contexts"},
        ]
    )
    write_tsv(summary, DISPLAY_DIR / "Figure8A_mechanism_evidence_ladder_source_data.tsv")

    ax.axis("off")
    x_positions = [0.05, 0.33, 0.62, 0.86]
    y = 0.58
    colors = ["#0072B2", "#D55E00", "#009E73", "#E69F00"]
    for i, row in enumerate(summary.itertuples(index=False)):
        x = x_positions[i]
        rect = mpl.patches.FancyBboxPatch(
            (x - 0.105, y - 0.16),
            0.20,
            0.30,
            boxstyle="round,pad=0.018,rounding_size=0.025",
            facecolor=colors[i],
            edgecolor="white",
            linewidth=0.8,
            alpha=0.95,
        )
        ax.add_patch(rect)
        ax.text(x, y + 0.045, row.layer, color="white", ha="center", va="center", fontsize=7.4, fontweight="bold")
        ax.text(x, y - 0.045, row.detail, color="white", ha="center", va="center", fontsize=6.2, wrap=True)
        if i < len(summary) - 1:
            ax.annotate(
                "",
                xy=(x_positions[i + 1] - 0.13, y),
                xytext=(x + 0.125, y),
                arrowprops={"arrowstyle": "->", "lw": 1.1, "color": "#555555"},
            )
    ax.text(0.5, 0.91, "Virtual KO -> predicted DRGs -> Reactome modules -> qPCR/WB handoff", ha="center", fontsize=8.2)
    ax.text(0.5, 0.12, "All arrows denote computational evidence flow, not biological causality.", ha="center", fontsize=6.6, color="#444444")
    add_panel_label(ax, letter)


def plot_panel_b(ax: plt.Axes, data: dict[str, pd.DataFrame], letter: str = "B") -> None:
    tier = data["tier"].copy()
    context_order = top_contexts(tier, 20)
    cell_order = context_order.groupby("celltype")["evidence_score"].max().sort_values(ascending=False).index.tolist()
    gene_order = context_order.groupby("knockout_gene")["evidence_score"].max().sort_values(ascending=False).index.tolist()
    matrix = tier.pivot_table(index="celltype", columns="knockout_gene", values="evidence_score", aggfunc="max")
    matrix = matrix.reindex(index=cell_order, columns=gene_order)
    write_tsv(matrix.reset_index(), DISPLAY_DIR / "Figure8B_celltype_by_KO_evidence_matrix_source_data.tsv")

    im = ax.imshow(matrix.values, aspect="auto", cmap="viridis", vmin=0, vmax=max(10, np.nanmax(matrix.values)))
    ax.set_xticks(np.arange(matrix.shape[1]))
    ax.set_xticklabels(matrix.columns, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(matrix.shape[0]))
    ax.set_yticklabels([label_celltype(x) for x in matrix.index])
    ax.set_title("Cell type by virtual KO evidence matrix")
    ax.set_xlabel("Virtual knockout gene")
    ax.set_ylabel("Cell population")
    ax.tick_params(length=0)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            val = matrix.values[i, j]
            if np.isfinite(val) and val >= 6:
                ax.text(j, i, f"{val:.1f}", ha="center", va="center", color="white", fontsize=5.3)
    cbar = plt.colorbar(im, ax=ax, fraction=0.035, pad=0.018)
    cbar.set_label("Evidence score")
    add_panel_label(ax, letter)


def select_representative_contexts(tier: pd.DataFrame) -> list[str]:
    preferred = ["fibroblasts|IL4R", "fibroblasts|CXCR4", "endothelial_cells|EDN1"]
    available = set(tier["context_key"])
    selected = [x for x in preferred if x in available]
    if len(selected) < 3:
        for key in top_contexts(tier, 8)["context_key"].tolist():
            if key not in selected:
                selected.append(key)
            if len(selected) == 3:
                break
    return selected[:3]


def plot_panel_c(ax: plt.Axes, data: dict[str, pd.DataFrame], letter: str = "C") -> None:
    drg = data["drg_long"]
    selected = select_representative_contexts(data["tier"])
    sub = drg[drg["context_key"].isin(selected)].copy()
    sub["abs_Z"] = sub["Z"].abs()
    y_cap = max(12.0, min(28.0, float(sub["minus_log10_p"].quantile(0.985)) + 1.5))
    sub["plot_minus_log10_p"] = sub["minus_log10_p"].clip(upper=y_cap)
    source = sub[["context_key", "context", "gene", "Z", "p.value", "p.adj", "minus_log10_p", "significant"]].copy()
    source["plot_minus_log10_p"] = sub["plot_minus_log10_p"]
    source["plot_cap"] = y_cap
    write_tsv(source, DISPLAY_DIR / "Figure8C_representative_virtual_KO_DRG_scatter_source_data.tsv")

    ax.axhline(-math.log10(0.05), color="#777777", lw=0.6, ls="--")
    offsets = {key: i * 0.18 for i, key in enumerate(selected)}
    for key in selected:
        part = sub[sub["context_key"] == key].copy()
        color = CELLTYPE_COLORS.get(part["celltype"].iloc[0], "#777777") if not part.empty else "#777777"
        ax.scatter(
            part["Z"] + offsets[key],
            part["plot_minus_log10_p"],
            s=np.where(part["significant"], 11, 5),
            alpha=np.where(part["significant"], 0.52, 0.12),
            color=color,
            edgecolor="none",
            label=part["context"].iloc[0] if not part.empty else key,
            rasterized=True,
        )
        labels = part.sort_values(["minus_log10_p", "abs_Z"], ascending=False).head(4)
        for _, row in labels.iterrows():
            label_y = min(float(row["plot_minus_log10_p"]) + 0.45, y_cap - 0.35)
            ax.text(row["Z"] + offsets[key], label_y, row["gene"], fontsize=5.2, ha="center", clip_on=True)
    ax.set_xlim(-5.2, 8.5)
    ax.set_ylim(0, y_cap)
    ax.set_xlabel("Predicted DRG Z score")
    ax.set_ylabel("-log10(p)")
    ax.set_title("Representative virtual KO DRG response")
    ax.legend(frameon=False, loc="upper right")
    ax.grid(alpha=0.15, linewidth=0.45)
    add_panel_label(ax, letter)


def plot_panel_d(ax: plt.Axes, data: dict[str, pd.DataFrame], letter: str = "D") -> None:
    heat = data["heat"]
    drg_summary = data["drg_summary"].sort_values("convergence_score", ascending=False)
    contexts = top_contexts(data["tier"], 14)["context"].tolist()
    genes = drg_summary["gene"].head(18).tolist()
    sub = heat[heat["context"].isin(contexts) & heat["gene"].isin(genes)].copy()
    write_tsv(sub[["gene", "context", "mean_Z"]], DISPLAY_DIR / "Figure8D_convergent_DRG_context_heatmap_source_data.tsv")
    pivot = sub.pivot_table(index="gene", columns="context", values="mean_Z", aggfunc="mean").reindex(genes)
    pivot = pivot.reindex(columns=[c for c in contexts if c in pivot.columns]).fillna(0)
    vmax = max(2.5, float(np.nanpercentile(np.abs(pivot.values), 98)))
    im = ax.imshow(pivot.values, aspect="auto", cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax))
    ax.set_xticks(np.arange(pivot.shape[1]))
    ax.set_xticklabels(pivot.columns, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(pivot.shape[0]))
    ax.set_yticklabels(pivot.index)
    ax.tick_params(length=0)
    ax.set_title("Convergent DRG response across top contexts")
    ax.set_xlabel("Virtual knockout context")
    ax.set_ylabel("Recurrent DRG")
    cbar = plt.colorbar(im, ax=ax, fraction=0.032, pad=0.015)
    cbar.set_label("Mean Z")
    add_panel_label(ax, letter)


def build_network_tables(data: dict[str, pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame]:
    tier = top_contexts(data["tier"], 8)
    drg = data["drg_long"]
    pathway = data["pathway"].sort_values(["supporting_runs_n", "minus_log10_fdr"], ascending=False).head(7)
    pathway_genes = []
    for _, row in pathway.iterrows():
        for gene in str(row["overlap_gene_union"]).split(";"):
            gene = gene.strip().upper()
            if gene:
                pathway_genes.append({"pathway": row["term_display"], "gene": gene, "supporting_runs_n": row["supporting_runs_n"]})
    pathway_genes = pd.DataFrame(pathway_genes)

    context_edges = []
    selected_drg_genes = set()
    for _, ctx in tier.iterrows():
        part = drg[(drg["context_key"] == ctx["context_key"]) & (drg["significant"])].copy()
        part["abs_Z"] = part["Z"].abs()
        # Prefer recurrent/pathway-linked DRGs, then strongest p/Z.
        linked = set(pathway_genes["gene"]) if not pathway_genes.empty else set()
        part["_linked"] = part["gene"].isin(linked)
        part = part.sort_values(["_linked", "minus_log10_p", "abs_Z"], ascending=False).head(4)
        for _, row in part.iterrows():
            selected_drg_genes.add(row["gene"])
            context_edges.append(
                {
                    "source": ctx["context"],
                    "target": row["gene"],
                    "source_type": "context",
                    "target_type": "drg",
                    "weight": min(float(row["minus_log10_p"]), 50.0),
                    "z_score": row["Z"],
                    "edge_label": "predicted_DRG",
                }
            )

    pathway_edges = []
    if not pathway_genes.empty:
        pg = pathway_genes[pathway_genes["gene"].isin(selected_drg_genes)].copy()
        for _, row in pg.drop_duplicates(["gene", "pathway"]).iterrows():
            pathway_edges.append(
                {
                    "source": row["gene"],
                    "target": row["pathway"],
                    "source_type": "drg",
                    "target_type": "pathway",
                    "weight": row["supporting_runs_n"],
                    "z_score": "",
                    "edge_label": "Reactome_overlap",
                }
            )
    edges = pd.DataFrame(context_edges + pathway_edges)

    node_rows = []
    for _, row in tier.iterrows():
        node_rows.append(
            {
                "node": row["context"],
                "node_type": "context",
                "celltype": row["celltype"],
                "knockout_gene": row["knockout_gene"],
                "evidence_score": row["evidence_score"],
            }
        )
    for gene in sorted(selected_drg_genes):
        node_rows.append({"node": gene, "node_type": "drg", "celltype": "", "knockout_gene": "", "evidence_score": ""})
    for pathway_name in pathway["term_display"].tolist():
        node_rows.append({"node": pathway_name, "node_type": "pathway", "celltype": "", "knockout_gene": "", "evidence_score": ""})
    nodes = pd.DataFrame(node_rows).drop_duplicates("node")
    write_tsv(nodes, NETWORK_DIR / "Figure8E_high_density_network_nodes.tsv")
    write_tsv(edges, NETWORK_DIR / "Figure8E_high_density_network_edges.tsv")
    return nodes, edges


def plot_panel_e(ax: plt.Axes, data: dict[str, pd.DataFrame], letter: str = "E") -> None:
    nodes, edges = build_network_tables(data)
    write_tsv(nodes, DISPLAY_DIR / "Figure8E_network_nodes_source_data.tsv")
    write_tsv(edges, DISPLAY_DIR / "Figure8E_network_edges_source_data.tsv")

    G = nx.DiGraph()
    for _, row in nodes.iterrows():
        G.add_node(row["node"], node_type=row["node_type"], celltype=row.get("celltype", ""), evidence_score=row.get("evidence_score", ""))
    for _, row in edges.iterrows():
        G.add_edge(row["source"], row["target"], weight=float(row["weight"]) if row["weight"] != "" else 1.0, edge_label=row["edge_label"])

    context_nodes = nodes[nodes["node_type"] == "context"]["node"].tolist()
    drg_nodes = sorted(nodes[nodes["node_type"] == "drg"]["node"].tolist(), key=lambda n: G.degree(n), reverse=True)[:18]
    pathway_nodes = nodes[nodes["node_type"] == "pathway"]["node"].tolist()
    pos = {}
    for i, node in enumerate(context_nodes):
        pos[node] = (0.05, 0.95 - i * (0.86 / max(len(context_nodes) - 1, 1)))
    for i, node in enumerate(drg_nodes):
        pos[node] = (0.50, 0.96 - i * (0.90 / max(len(drg_nodes) - 1, 1)))
    for i, node in enumerate(pathway_nodes):
        pos[node] = (0.92, 0.94 - i * (0.86 / max(len(pathway_nodes) - 1, 1)))

    ax.axis("off")
    for source, target, attr in G.edges(data=True):
        if source not in pos or target not in pos:
            continue
        sx, sy = pos[source]
        tx, ty = pos[target]
        color = "#999999" if attr["edge_label"] == "predicted_DRG" else "#77AADD"
        lw = 0.35 + min(attr.get("weight", 1), 24) / 24 * 1.0
        ax.plot([sx, tx], [sy, ty], color=color, lw=lw, alpha=0.38, zorder=1)
    for node in context_nodes:
        if node not in pos:
            continue
        x, y = pos[node]
        cell = nodes.loc[nodes["node"] == node, "celltype"].iloc[0]
        ax.scatter(x, y, s=78, color=CELLTYPE_COLORS.get(cell, NODE_COLORS["context"]), edgecolor="white", linewidth=0.5, zorder=3)
        ax.text(x - 0.018, y, node, ha="right", va="center", fontsize=5.4)
    for node in drg_nodes:
        x, y = pos[node]
        ax.scatter(x, y, s=42 + G.degree(node) * 8, color=NODE_COLORS["drg"], edgecolor="white", linewidth=0.5, zorder=3, alpha=0.95)
        ax.text(x, y, node, ha="center", va="center", fontsize=5.3, color="white", fontweight="bold")
    for node in pathway_nodes:
        if node not in pos:
            continue
        x, y = pos[node]
        ax.scatter(x, y, s=86, marker="s", color=NODE_COLORS["pathway"], edgecolor="white", linewidth=0.5, zorder=3)
        ax.text(x + 0.018, y, node, ha="left", va="center", fontsize=5.4)
    ax.text(0.50, 1.085, "KO-DRG-Reactome candidate network", ha="center", fontsize=8.2)
    ax.text(0.05, 1.012, "KO context", ha="center", fontsize=6.4, fontweight="bold")
    ax.text(0.50, 1.012, "Predicted DRGs", ha="center", fontsize=6.4, fontweight="bold")
    ax.text(0.92, 1.012, "Reactome modules", ha="center", fontsize=6.4, fontweight="bold")
    add_panel_label(ax, letter)


def plot_panel_f(ax: plt.Axes, data: dict[str, pd.DataFrame], letter: str = "F") -> None:
    tier = top_contexts(data["tier"], 12)
    ora = data["ora_by_run"]
    top_paths = data["pathway"].sort_values(["supporting_runs_n", "minus_log10_fdr"], ascending=False).head(10)["term_short"].tolist()
    sub = ora[ora["context_key"].isin(tier["context_key"]) & ora["term_short"].isin(top_paths)].copy()
    sub = sub[sub["fdr_bh_within_run"] < 0.05].copy()
    sub["term_display"] = sub["term_short"].apply(lambda x: short_term(x, 28))
    write_tsv(sub, DISPLAY_DIR / "Figure8F_context_pathway_ORA_matrix_source_data.tsv")
    if sub.empty:
        ax.text(0.5, 0.5, "No significant context-pathway entries", ha="center", va="center")
        add_panel_label(ax, letter)
        return
    x_order = tier["context"].tolist()
    y_order = [short_term(x, 28) for x in top_paths if short_term(x, 28) in set(sub["term_display"])]
    x_map = {x: i for i, x in enumerate(x_order)}
    y_map = {y: i for i, y in enumerate(y_order)}
    xs = sub["context"].map(x_map)
    ys = sub["term_display"].map(y_map)
    sizes = 12 + sub["overlap_n"].fillna(0).to_numpy() * 7
    sc = ax.scatter(xs, ys, s=sizes, c=sub["minus_log10_fdr"], cmap="plasma", edgecolor="white", linewidth=0.4)
    ax.set_xticks(np.arange(len(x_order)))
    ax.set_xticklabels(x_order, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(len(y_order)))
    ax.set_yticklabels(y_order)
    ax.invert_yaxis()
    ax.set_title("Context-specific Reactome enrichment")
    ax.set_xlabel("Virtual knockout context")
    ax.set_ylabel("Reactome pathway")
    ax.grid(alpha=0.13, linewidth=0.45)
    cbar = plt.colorbar(sc, ax=ax, fraction=0.032, pad=0.015)
    cbar.set_label("-log10(FDR)")
    add_panel_label(ax, letter)


def plot_panel_g(ax: plt.Axes, data: dict[str, pd.DataFrame], letter: str = "G") -> None:
    align = data["alignment"].sort_values(["tier1_runs_n", "max_evidence_score"], ascending=False).copy()
    write_tsv(align, DISPLAY_DIR / "Figure8G_candidate_niche_alignment_source_data.tsv")
    y = np.arange(len(align))
    ax.scatter(align["tier1_runs_n"], y, s=30 + align["total_sig_drg_n"] / max(align["total_sig_drg_n"].max(), 1) * 220,
               c=align["max_evidence_score"], cmap="viridis", edgecolor="white", linewidth=0.45)
    ax.set_yticks(y)
    ax.set_yticklabels(align["cell_label"])
    ax.invert_yaxis()
    ax.set_xlabel("Tier1 virtual KO contexts")
    ax.set_title("Figure7 niche alignment with Figure8 perturbation burden")
    ax.grid(axis="x", alpha=0.18, linewidth=0.45)
    for i, row in enumerate(align.itertuples(index=False)):
        ax.text(row.tier1_runs_n + 0.25, i, f"{int(row.total_sig_drg_n)} DRG pairs", va="center", fontsize=5.8)
    cbar = plt.colorbar(ax.collections[0], ax=ax, fraction=0.035, pad=0.018)
    cbar.set_label("Max evidence")
    add_panel_label(ax, letter)


def plot_panel_h(ax: plt.Axes, data: dict[str, pd.DataFrame], letter: str = "H") -> None:
    handoff = data["handoff"].copy()
    tier_order = {"Tier1_main": 0, "Tier2_supplement": 1, "Archive_only": 2}
    handoff["_tier_order"] = handoff["tier"].map(tier_order).fillna(9)
    handoff = handoff.sort_values(["_tier_order", "evidence_score"], ascending=[True, False]).head(14)
    feature_rows = []
    for _, row in handoff.iterrows():
        feature_rows.append(
            {
                "context": row["context"],
                "evidence_score": row["evidence_score"],
                "sig_DRG_scaled": row["significant_drg_n"] / max(handoff["significant_drg_n"].max(), 1),
                "WB_qPCR_panel": 1.0 if str(row["in_wb_qpcr_assay_panel"]).lower() == "true" else 0.45,
                "standard_run": 0.25 if row["fallback_parameter_flag"] == "YES" else 1.0,
                "tier": row["tier"],
                "validation_priority": row["validation_priority"],
            }
        )
    feat = pd.DataFrame(feature_rows)
    write_tsv(feat, DISPLAY_DIR / "Figure8H_qPCR_WB_candidate_priority_source_data.tsv")
    matrix = feat[["evidence_score", "sig_DRG_scaled", "WB_qPCR_panel", "standard_run"]].copy()
    matrix["evidence_score"] = matrix["evidence_score"] / max(matrix["evidence_score"].max(), 1)
    im = ax.imshow(matrix.values, aspect="auto", cmap="YlGnBu", vmin=0, vmax=1)
    ax.set_xticks(np.arange(matrix.shape[1]))
    ax.set_xticklabels(["Evidence", "DRG burden", "qPCR/WB", "Std params"], rotation=35, ha="right")
    ax.set_yticks(np.arange(len(feat)))
    ax.set_yticklabels(feat["context"])
    ax.tick_params(length=0)
    ax.set_title("Experimental handoff priority map")
    for i, row in feat.iterrows():
        tier_color = TIER_COLORS.get(row["tier"], "#888888")
        ax.scatter(-0.75, i, s=28, color=tier_color, clip_on=False)
    cbar = plt.colorbar(im, ax=ax, fraction=0.032, pad=0.015)
    cbar.set_label("Scaled priority")
    add_panel_label(ax, letter)


def render_panels(data: dict[str, pd.DataFrame]) -> None:
    specs = [
        ("Figure8A_high_density_evidence_ladder", (7.2, 2.4), lambda ax: plot_panel_a(ax, data, "A")),
        ("Figure8B_high_density_celltype_KO_matrix", (6.2, 4.6), lambda ax: plot_panel_b(ax, data, "B")),
        ("Figure8C_high_density_representative_DRG_scatter", (6.2, 4.1), lambda ax: plot_panel_c(ax, data, "C")),
        ("Figure8D_high_density_convergent_DRG_heatmap", (7.1, 5.0), lambda ax: plot_panel_d(ax, data, "D")),
        ("Figure8E_high_density_KO_DRG_pathway_network", (7.6, 5.2), lambda ax: plot_panel_e(ax, data, "E")),
        ("Figure8F_high_density_context_pathway_matrix", (7.2, 4.8), lambda ax: plot_panel_f(ax, data, "F")),
        ("Figure8G_high_density_niche_alignment", (5.4, 4.1), lambda ax: plot_panel_g(ax, data, "G")),
        ("Figure8H_high_density_experiment_handoff", (6.2, 4.8), lambda ax: plot_panel_h(ax, data, "H")),
    ]
    for stem, figsize, fn in specs:
        fig, ax = plt.subplots(figsize=figsize)
        fn(ax)
        fig.tight_layout()
        save_fig(fig, stem, panel=True)


def render_combined(data: dict[str, pd.DataFrame]) -> None:
    fig = plt.figure(figsize=(15.4, 19.2))
    gs = fig.add_gridspec(
        5,
        2,
        height_ratios=[0.48, 1.18, 1.46, 1.20, 0.98],
        width_ratios=[1, 1],
        left=0.11,
        right=0.985,
        top=0.952,
        bottom=0.045,
        hspace=0.55,
        wspace=0.38,
    )
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])
    ax_d = fig.add_subplot(gs[2, 0])
    ax_e = fig.add_subplot(gs[2, 1])
    ax_f = fig.add_subplot(gs[3, 0])
    ax_g = fig.add_subplot(gs[3, 1])
    ax_h = fig.add_subplot(gs[4, :])
    plot_panel_a(ax_a, data, "A")
    plot_panel_b(ax_b, data, "B")
    plot_panel_c(ax_c, data, "C")
    plot_panel_d(ax_d, data, "D")
    plot_panel_e(ax_e, data, "E")
    plot_panel_f(ax_f, data, "F")
    plot_panel_g(ax_g, data, "G")
    plot_panel_h(ax_h, data, "H")
    fig.suptitle("Figure 8. High-density virtual perturbation map of candidate neurogenic-inflammatory niches", x=0.02, y=0.985, ha="left", fontsize=12, fontweight="bold")
    fig.text(0.02, 0.018, "Boundary: computational scTenifoldKnk virtual knockout predictions only; not causal proof, clinical biomarker validation, or drug-efficacy evidence.", fontsize=7, ha="left")
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(FIG_DIR / f"Figure8_high_density_mechanism_redesign_phase6f.{ext}", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def write_reports(data: dict[str, pd.DataFrame]) -> None:
    tier = data["tier"]
    top = top_contexts(tier, 10)
    nodes_path = NETWORK_DIR / "Figure8E_high_density_network_nodes.tsv"
    edges_path = NETWORK_DIR / "Figure8E_high_density_network_edges.tsv"
    node_n = len(read_tsv(nodes_path)) if nodes_path.exists() else 0
    edge_n = len(read_tsv(edges_path)) if edges_path.exists() else 0
    panel_map = pd.DataFrame(
        [
            ["A", "Figure8A_mechanism_evidence_ladder_source_data.tsv", "Evidence flow from virtual KO to experimental handoff"],
            ["B", "Figure8B_celltype_by_KO_evidence_matrix_source_data.tsv", "Where virtual KO evidence concentrates across cell types and genes"],
            ["C", "Figure8C_representative_virtual_KO_DRG_scatter_source_data.tsv", "Representative DRG response distributions for selected contexts"],
            ["D", "Figure8D_convergent_DRG_context_heatmap_source_data.tsv", "Recurrent downstream genes across top contexts"],
            ["E", "Figure8E_network_nodes_source_data.tsv; Figure8E_network_edges_source_data.tsv", "Candidate KO-DRG-Reactome network"],
            ["F", "Figure8F_context_pathway_ORA_matrix_source_data.tsv", "Context-specific Reactome enrichment matrix"],
            ["G", "Figure8G_candidate_niche_alignment_source_data.tsv", "Figure7 candidate-niche alignment with Figure8 burden"],
            ["H", "Figure8H_qPCR_WB_candidate_priority_source_data.tsv", "qPCR/WB handoff priority map"],
        ],
        columns=["panel", "source_data", "scientific_question"],
    )
    write_tsv(panel_map, REPORT_DIR / "Figure8_high_density_panel_source_map.tsv")

    legend = """# Figure8 high-density legend

Figure 8. High-density virtual perturbation map of candidate neurogenic-inflammatory niches in HS. (A) Evidence-flow schematic linking focused virtual knockout contexts to predicted downstream-regulated genes (DRGs), convergent Reactome modules, and qPCR/WB-oriented follow-up candidates. (B) Cell population by virtual knockout gene matrix showing integrated evidence scores. (C) Representative virtual knockout DRG response scatterplots for selected high-priority contexts; points represent gene-context predictions and labeled genes indicate the most statistically prominent predicted DRGs. (D) Heatmap of recurrent DRG Z scores across top virtual knockout contexts. (E) Candidate KO-DRG-Reactome network connecting high-ranking virtual knockout contexts to selected predicted DRGs and Reactome modules. (F) Context-specific Reactome enrichment matrix for top virtual knockout contexts. (G) Alignment between Figure7 candidate interaction/pathway niches and Figure8 perturbation burden. (H) qPCR/WB follow-up priority map.

All panels are computational virtual perturbation predictions and support candidate-prioritization language only.
"""
    (REPORT_DIR / "Figure8_high_density_legend.md").write_text(legend, encoding="utf-8")

    boundary = """# Figure8 high-density interpretation boundary

Allowed claims:
- candidate virtual knockout context
- predicted downstream-regulated genes
- predicted Reactome pathway convergence
- candidate cell niche alignment
- qPCR/WB follow-up priority

Forbidden claims:
- causal gene or causal cell
- experimentally proven mechanism
- clinical diagnostic biomarker
- validated therapeutic target
- drug efficacy

JAK1 fallback remains a sensitivity-level run if shown in source tables.
"""
    (REPORT_DIR / "Figure8_high_density_interpretation_boundary.md").write_text(boundary, encoding="utf-8")

    quality = """# Figure8 high-density quality audit

1. Replaced low-density run-completion bar panels with mechanism-oriented matrix, DRG scatter, heatmap, and network panels: PASS.
2. Every panel has exported source data: PASS.
3. Network panel uses explicit node/edge tables: PASS.
4. Figure remains white-background, vector-exported, and colorblind-aware: PASS.
5. Claim-boundary text is retained: PASS.
6. Remaining issue: this is not final submission artwork until all manuscript figures share one typographic system.
7. Remaining issue: network edges are visual summaries of computed associations and Reactome overlap, not causal edges.
"""
    (REPORT_DIR / "Figure8_high_density_quality_audit.md").write_text(quality, encoding="utf-8")

    top_lines = [
        f"- {row.context} | {row.tier} | evidence_score={row.evidence_score:.2f} | significant_DRG={int(row.significant_drg_n)}"
        for row in top.itertuples(index=False)
    ]
    report = [
        "# Phase6F Figure8 high-density redesign report",
        "",
        f"Generated: {now()}",
        "",
        "## Status",
        "Completed.",
        "",
        "## What changed",
        "- Moved completion-audit logic out of the main visual emphasis.",
        "- Added high-density cell type by KO evidence matrix.",
        "- Added representative DRG response scatter panel.",
        "- Expanded convergent DRG heatmap.",
        "- Added KO-DRG-Reactome network with explicit node/edge source tables.",
        "- Added context-specific Reactome matrix and experimental handoff priority map.",
        "",
        "## Network summary",
        f"- Network nodes: {node_n}",
        f"- Network edges: {edge_n}",
        "",
        "## Top contexts",
        *top_lines,
        "",
        "## Outputs",
        f"- {FIG_DIR / 'Figure8_high_density_mechanism_redesign_phase6f.png'}",
        f"- {FIG_DIR / 'Figure8_high_density_mechanism_redesign_phase6f.pdf'}",
        f"- {FIG_DIR / 'Figure8_high_density_mechanism_redesign_phase6f.svg'}",
        f"- Panel directory: {PANEL_DIR}",
        f"- Source data directory: {DISPLAY_DIR}",
        "",
        "## Claim boundary",
        "This redesigned figure supports candidate virtual perturbation and pathway-prioritization language only.",
    ]
    (REPORT_DIR / "phase6f_high_density_redesign_report.md").write_text("\n".join(report), encoding="utf-8")

    copyable = [
        "【PHASE 6F Figure8 高信息密度重构可复制汇报】",
        "",
        "1. 完成状态：Completed",
        "",
        f"2. 输出目录：{PHASE_DIR}",
        "",
        "3. 本轮做了什么：",
        "- 没有重跑 scTenifoldKnk；",
        "- 使用 Phase6D 的详细 DRG 长表、Reactome by-run 表、tiering 表和 handoff 表；",
        "- 将 Figure8 从审计型统计图重构为机制候选网络型图；",
        "- 新增 cell type x KO gene evidence matrix、代表性 DRG response scatter、KO-DRG-Reactome network、context-specific Reactome matrix；",
        "- 每个 panel 均输出 source data；",
        "- 输出 PNG/PDF/SVG。",
        "",
        "4. 主图文件：",
        f"- {FIG_DIR / 'Figure8_high_density_mechanism_redesign_phase6f.png'}",
        f"- {FIG_DIR / 'Figure8_high_density_mechanism_redesign_phase6f.pdf'}",
        f"- {FIG_DIR / 'Figure8_high_density_mechanism_redesign_phase6f.svg'}",
        "",
        "5. 网络表：",
        f"- {nodes_path}",
        f"- {edges_path}",
        "",
        "6. 结论边界：",
        "该图仍只能支持 candidate virtual KO context、predicted DRG、predicted Reactome convergence、candidate niche alignment 和 qPCR/WB follow-up priority。不能声称真实因果、真实关键细胞、临床诊断标志物或药物靶点已经成立。",
    ]
    (REPORT_DIR / "phase6f_copyable_report.md").write_text("\n".join(copyable), encoding="utf-8")


def copy_to_data_root() -> None:
    if not DATA_ROOT.exists():
        return
    fig_target = DATA_ROOT / "04_figures" / "Phase6F_Figure8_high_density"
    source_target = DATA_ROOT / "03_figure_source_data" / "Figure8_Phase6F_high_density"
    report_target = DATA_ROOT / "02_intermediate_results" / "Phase6F_Figure8_high_density_reports"
    for p in [fig_target, source_target, report_target]:
        p.mkdir(parents=True, exist_ok=True)
    for path in FIG_DIR.glob("Figure8_high_density_mechanism_redesign_phase6f.*"):
        shutil.copy2(path, fig_target / path.name)
    for path in PANEL_DIR.glob("*"):
        if path.is_file():
            shutil.copy2(path, fig_target / path.name)
    for path in DISPLAY_DIR.glob("*.tsv"):
        shutil.copy2(path, source_target / path.name)
    for path in NETWORK_DIR.glob("*.tsv"):
        shutil.copy2(path, source_target / path.name)
    for path in REPORT_DIR.glob("*"):
        if path.is_file():
            shutil.copy2(path, report_target / path.name)


def main() -> None:
    mkdirs()
    log("START Phase6F Figure8 high-density redesign")
    apply_style()
    data = prepare_data(load_inputs())
    render_panels(data)
    render_combined(data)
    write_reports(data)
    copy_to_data_root()
    log("DONE Phase6F Figure8 high-density redesign")


if __name__ == "__main__":
    main()
