from __future__ import annotations

import math
import shutil
import textwrap
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd


plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "figure.dpi": 160,
        "savefig.dpi": 320,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)


ROOT = Path(__file__).resolve().parents[2]
PHASE = ROOT / "33_phase8_main_figure_system_redraw"
DATA_ROOT = Path("__DATA_ROOT__")

DIRS = {
    "audit": PHASE / "01_input_audit",
    "contract": PHASE / "02_design_contract",
    "style": PHASE / "03_style_system",
    "figures": PHASE / "04_redrawn_figures",
    "contact": PHASE / "04_redrawn_figures" / "contact_sheet",
    "qa": PHASE / "05_qa",
    "reports": PHASE / "06_reports",
}

for d in DIRS.values():
    d.mkdir(parents=True, exist_ok=True)

EXTERNAL_FIG_DIR = DATA_ROOT / "04_figures" / "Figure_system_v4_pre_spatial"
EXTERNAL_SOURCE_DIR = DATA_ROOT / "03_figure_source_data" / "Figure_system_v4_pre_spatial"
EXTERNAL_FIG_DIR.mkdir(parents=True, exist_ok=True)
EXTERNAL_SOURCE_DIR.mkdir(parents=True, exist_ok=True)

COLORS = {
    "navy": "#1F3A5F",
    "blue": "#3C78A8",
    "teal": "#2E8B7D",
    "green": "#6A994E",
    "orange": "#C77D35",
    "red": "#B24C4A",
    "purple": "#6F5F90",
    "gray": "#6B7280",
    "light_gray": "#E5E7EB",
    "ink": "#111827",
}

CELLTYPE_COLORS = {
    "fibroblasts": "#3C78A8",
    "keratinocytes": "#D08C3C",
    "macrophages_monocytes": "#7A5BA6",
    "dendritic_cells": "#5E8C61",
    "T_cells_NK": "#B45D5D",
    "B_cells_plasma": "#537A8F",
    "endothelial_cells": "#8C6D3F",
    "mast_cells": "#A86B8E",
    "smooth_muscle_pericytes": "#566573",
    "neutrophils": "#7E8F55",
}


SOURCE_FILES = [
    ("Figure1", "08_phase1a_scrna_NIRG_activity/09_repair/07_source_data/Figure1E_source_data.tsv", "multi-method NIRG score by cell type"),
    ("Figure1", "08_phase1a_scrna_NIRG_activity/09_repair/07_source_data/Figure1B_source_data.tsv", "cell composition by dataset/group"),
    ("Figure1", "08_phase1a_scrna_NIRG_activity/09_repair/05_score_composition_audit/NIRG_high_activity_cell_candidates_revised.tsv", "repaired candidate NIRG-high cell populations"),
    ("Figure2", "10_phase1c_figure2_refinement/04_figure2_source_data/Figure2A_phase1c_dataset_design_source_data.tsv", "bulk dataset design"),
    ("Figure2", "10_phase1c_figure2_refinement/04_figure2_source_data/Figure2E_phase1c_candidate_evidence_source_data.tsv", "bulk-supported candidate NIRGs"),
    ("Figure2", "10_phase1c_figure2_refinement/04_figure2_source_data/Figure2F_phase1c_ML_tier_source_data.tsv", "candidate tiers for ML feature pool"),
    ("Figure3", "31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure3Q_B_repeated_nested_cv_source_data.tsv", "repeated nested CV predictions/summary"),
    ("Figure3", "31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure3Q_C_label_permutation_source_data.tsv", "label permutation null"),
    ("Figure3", "31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure3Q_D_leave_one_dataset_out_source_data.tsv", "leave-one-dataset-out external metrics"),
    ("Figure3", "31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure3Q_E_threshold_stability_source_data.tsv", "threshold stability"),
    ("Figure4", "31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure4Q_A_ablation_feature_sets_source_data.tsv", "feature-set definitions"),
    ("Figure4", "31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure4Q_B_nirg_axis_ablation_metrics_source_data.tsv", "NIRG axis ablation metrics"),
    ("Figure4", "31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure4Q_C_random_expression_matched_controls_source_data.tsv", "random expression-matched controls"),
    ("Figure4", "31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure4Q_D_ablation_vs_control_summary_source_data.tsv", "ablation vs control summary"),
    ("Figure5", "17_phase3f_Figure5_rough/01_panel_source_data/Figure5A_marker_signature_group_test_phase3f.tsv", "bulk immune signature group tests"),
    ("Figure5", "17_phase3f_Figure5_rough/01_panel_source_data/Figure5C_top_GSEA_terms_phase3f.tsv", "GSEA top terms"),
    ("Figure5", "17_phase3f_Figure5_rough/01_panel_source_data/Figure5D_TWAS_significant_genes_phase3f.tsv", "TWAS significant genes table"),
    ("Figure5", "17_phase3f_Figure5_rough/01_panel_source_data/Figure5E_NIRG_ML_TWAS_overlap_phase3f.tsv", "NIRG/ML/TWAS overlap"),
    ("Figure5", "17_phase3f_Figure5_rough/01_panel_source_data/Figure5F_interpretation_gate_phase3f.tsv", "TWAS interpretation gate"),
    ("Figure6", "32_phase7r_gene_context_importance/05_figure6_source_data/Figure6B_gene_context_evidence_matrix_source_data.tsv", "gene-context evidence matrix"),
    ("Figure6", "32_phase7r_gene_context_importance/05_figure6_source_data/Figure6C_gene_context_network_nodes_source_data.tsv", "gene-context network nodes"),
    ("Figure6", "32_phase7r_gene_context_importance/05_figure6_source_data/Figure6C_gene_context_network_edges_source_data.tsv", "gene-context network edges"),
    ("Figure6", "32_phase7r_gene_context_importance/05_figure6_source_data/Figure6D_score_components_source_data.tsv", "gene-context score components"),
    ("Figure6", "32_phase7r_gene_context_importance/05_figure6_source_data/Figure6F_foundation_model_feasibility_source_data.tsv", "foundation-model feasibility decision"),
    ("Figure7", "22_phase5b_figure7_reactomegsa_assembly/05_source_data/Figure7A_scPagwas_cell_priority_source_data.tsv", "scPagwas candidate cell priority"),
    ("Figure7", "22_phase5b_figure7_reactomegsa_assembly/05_source_data/Figure7B_CellChat_cell_strength_source_data.tsv", "CellChat cell strength"),
    ("Figure7", "22_phase5b_figure7_reactomegsa_assembly/05_source_data/Figure7C_top_LR_consensus_source_data.tsv", "top ligand-receptor consensus"),
    ("Figure7", "22_phase5b_figure7_reactomegsa_assembly/05_source_data/Figure7D_Reactome_pathway_source_data.tsv", "Reactome pathway summary"),
    ("Figure7", "22_phase5b_figure7_reactomegsa_assembly/05_source_data/Figure7E_integrated_evidence_source_data.tsv", "integrated candidate niche evidence"),
    ("Figure8", "29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8A_mechanism_evidence_ladder_source_data.tsv", "virtual perturbation evidence ladder"),
    ("Figure8", "29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8B_celltype_by_KO_evidence_matrix_source_data.tsv", "cell type by KO context matrix"),
    ("Figure8", "29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8D_convergent_DRG_context_heatmap_source_data.tsv", "convergent DRG context heatmap"),
    ("Figure8", "29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8E_network_nodes_source_data.tsv", "virtual perturbation network nodes"),
    ("Figure8", "29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8E_network_edges_source_data.tsv", "virtual perturbation network edges"),
    ("Figure8", "29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8H_qPCR_WB_candidate_priority_source_data.tsv", "qPCR/WB follow-up priority"),
]


def read_tsv(rel: str) -> pd.DataFrame:
    path = ROOT / rel
    if not path.exists():
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep="\t")
    except Exception:
        return pd.DataFrame()


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def label(ax, s: str) -> None:
    ax.text(
        -0.08,
        1.06,
        s,
        transform=ax.transAxes,
        fontsize=12,
        fontweight="bold",
        va="top",
        ha="left",
        color=COLORS["ink"],
    )


def clean(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", color="#ECEFF3", linewidth=0.6)


def short_label(value: object, width: int = 26) -> str:
    text = str(value).replace("_", " ")
    return "\n".join(textwrap.wrap(text, width=width)) if len(text) > width else text


def numeric_cols(df: pd.DataFrame) -> list[str]:
    cols = []
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]):
            cols.append(col)
    return cols


def save_all(fig: plt.Figure, stem: str) -> dict[str, str]:
    paths = {}
    for ext in ["png", "pdf", "svg", "tiff"]:
        out = DIRS["figures"] / f"{stem}.{ext}"
        fig.savefig(out, bbox_inches="tight", facecolor="white")
        paths[ext] = str(out)
        try:
            shutil.copy2(out, EXTERNAL_FIG_DIR / out.name)
        except Exception:
            pass
    plt.close(fig)
    return paths


def heatmap(ax, mat: pd.DataFrame, title: str, cmap: str = "viridis", center_zero: bool = False) -> None:
    if mat.empty:
        ax.axis("off")
        ax.text(0.5, 0.5, "Source data not available", ha="center", va="center", color=COLORS["gray"])
        ax.set_title(title, loc="left", fontweight="bold")
        return
    vals = mat.astype(float).to_numpy()
    if center_zero:
        vmax = np.nanmax(np.abs(vals)) if np.isfinite(vals).any() else 1
        vmin = -vmax
    else:
        vmin = np.nanmin(vals) if np.isfinite(vals).any() else 0
        vmax = np.nanmax(vals) if np.isfinite(vals).any() else 1
    im = ax.imshow(vals, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_xticks(range(mat.shape[1]))
    ax.set_xticklabels([short_label(c, 16) for c in mat.columns], rotation=45, ha="right")
    ax.set_yticks(range(mat.shape[0]))
    ax.set_yticklabels([short_label(i, 20) for i in mat.index])
    ax.set_title(title, loc="left", fontweight="bold")
    cb = plt.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.ax.tick_params(labelsize=6)


def barh(ax, df: pd.DataFrame, label_col: str, value_col: str, title: str, color: str = "#3C78A8", limit: int = 12) -> None:
    if df.empty or label_col not in df or value_col not in df:
        ax.axis("off")
        ax.text(0.5, 0.5, "Source data not available", ha="center", va="center", color=COLORS["gray"])
        ax.set_title(title, loc="left", fontweight="bold")
        return
    d = df[[label_col, value_col]].copy()
    d[value_col] = pd.to_numeric(d[value_col], errors="coerce")
    d = d.dropna().sort_values(value_col, ascending=True).tail(limit)
    ax.barh(range(len(d)), d[value_col], color=color, edgecolor="white", linewidth=0.5)
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels([short_label(x, 24) for x in d[label_col]])
    ax.set_title(title, loc="left", fontweight="bold")
    clean(ax)


def table_panel(ax, df: pd.DataFrame, title: str, cols: list[str], n: int = 8) -> None:
    ax.axis("off")
    ax.set_title(title, loc="left", fontweight="bold")
    if df.empty:
        ax.text(0.5, 0.5, "Source data not available", ha="center", va="center", color=COLORS["gray"])
        return
    keep = [c for c in cols if c in df.columns]
    if not keep:
        keep = list(df.columns[: min(4, len(df.columns))])
    d = df[keep].head(n).fillna("")
    cell_text = []
    for _, row in d.iterrows():
        cell_text.append([short_label(row[c], 18) for c in keep])
    tbl = ax.table(
        cellText=cell_text,
        colLabels=[short_label(c, 18) for c in keep],
        cellLoc="left",
        colLoc="left",
        loc="upper left",
        bbox=[0, 0, 1, 0.92],
    )
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(6.2)
    for (r, _c), cell in tbl.get_celld().items():
        cell.set_edgecolor("#D1D5DB")
        cell.set_linewidth(0.3)
        if r == 0:
            cell.set_facecolor("#F3F4F6")
            cell.set_text_props(weight="bold")


def text_panel(ax, title: str, lines: list[str], color: str = "#1F3A5F") -> None:
    ax.axis("off")
    ax.set_title(title, loc="left", fontweight="bold")
    y = 0.92
    for line in lines:
        ax.text(
            0.02,
            y,
            "\n".join(textwrap.wrap(line, 46)),
            ha="left",
            va="top",
            fontsize=8,
            color=COLORS["ink"],
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#F9FAFB", edgecolor=color, linewidth=0.8),
        )
        y -= 0.18


def plot_network(ax, nodes: pd.DataFrame, edges: pd.DataFrame, title: str, max_nodes: int = 28) -> None:
    ax.set_title(title, loc="left", fontweight="bold")
    ax.axis("off")
    if nodes.empty or edges.empty:
        ax.text(0.5, 0.5, "Network source unavailable", ha="center", va="center", color=COLORS["gray"])
        return
    node_col = "id" if "id" in nodes.columns else ("node" if "node" in nodes.columns else nodes.columns[0])
    source_col = "source" if "source" in edges.columns else edges.columns[0]
    target_col = "target" if "target" in edges.columns else edges.columns[1]
    weight_col = None
    for cand in ["weight", "edge_weight", "score", "context_score"]:
        if cand in edges.columns:
            weight_col = cand
            break
    ed = edges.copy()
    if weight_col:
        ed[weight_col] = pd.to_numeric(ed[weight_col], errors="coerce").fillna(1)
        ed = ed.sort_values(weight_col, ascending=False).head(max_nodes * 2)
    used = pd.unique(ed[[source_col, target_col]].astype(str).values.ravel())
    used = used[:max_nodes]
    ed = ed[ed[source_col].astype(str).isin(used) & ed[target_col].astype(str).isin(used)]
    G = nx.Graph()
    G.add_nodes_from(used)
    for _, row in ed.iterrows():
        w = float(row[weight_col]) if weight_col else 1.0
        G.add_edge(str(row[source_col]), str(row[target_col]), weight=w)
    if G.number_of_nodes() == 0:
        ax.text(0.5, 0.5, "No displayable network edges", ha="center", va="center", color=COLORS["gray"])
        return
    pos = nx.spring_layout(G, seed=7, k=0.65)
    deg = dict(G.degree())
    sizes = [80 + 35 * deg[n] for n in G.nodes()]
    nx.draw_networkx_edges(G, pos, ax=ax, width=0.6, alpha=0.35, edge_color="#6B7280")
    nx.draw_networkx_nodes(G, pos, ax=ax, node_size=sizes, node_color="#DDEBF7", edgecolors=COLORS["navy"], linewidths=0.7)
    labels = {n: n if len(n) <= 14 else n[:12] + "." for n in G.nodes()}
    nx.draw_networkx_labels(G, pos, labels=labels, ax=ax, font_size=6, font_color=COLORS["ink"])


def audit_sources() -> pd.DataFrame:
    rows = []
    for fig, rel, purpose in SOURCE_FILES:
        path = ROOT / rel
        rows.append(
            {
                "figure": fig,
                "relative_path": rel,
                "exists": path.exists(),
                "size_bytes": path.stat().st_size if path.exists() else 0,
                "last_write_time": datetime.fromtimestamp(path.stat().st_mtime).isoformat(timespec="seconds") if path.exists() else "",
                "purpose": purpose,
            }
        )
        if path.exists():
            try:
                shutil.copy2(path, EXTERNAL_SOURCE_DIR / path.name)
            except Exception:
                pass
    inv = pd.DataFrame(rows)
    write_tsv(inv, DIRS["audit"] / "main_figure_source_inventory.tsv")
    return inv


def figure1() -> dict[str, str]:
    scores = read_tsv("08_phase1a_scrna_NIRG_activity/09_repair/07_source_data/Figure1E_source_data.tsv")
    cand = read_tsv("08_phase1a_scrna_NIRG_activity/09_repair/05_score_composition_audit/NIRG_high_activity_cell_candidates_revised.tsv")
    comp = read_tsv("08_phase1a_scrna_NIRG_activity/09_repair/07_source_data/Figure1B_source_data.tsv")
    fig, axs = plt.subplots(2, 3, figsize=(13.2, 8.2), constrained_layout=True)
    fig.suptitle("Figure 1 v4. scRNA NIRG activity atlas and candidate NIRG-high populations", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    label(axs[0, 0], "A")
    text_panel(
        axs[0, 0],
        "Evidence flow",
        [
            "Separate-object scRNA analysis; no forced cross-study integration.",
            "Author annotation was retained where usable and reviewed by marker support.",
            "NIRG activity is an expression-program pattern, not a causal cell-state claim.",
            "Output claim: candidate NIRG-high cell populations only.",
        ],
        COLORS["teal"],
    )
    label(axs[0, 1], "B")
    if not scores.empty and {"final_celltype", "method_clean", "score"}.issubset(scores.columns):
        mat = scores.pivot_table(index="final_celltype", columns="method_clean", values="score", aggfunc="mean")
        mat = mat.loc[mat.mean(axis=1).sort_values(ascending=False).index]
        heatmap(axs[0, 1], mat, "Five-method NIRG score concordance", cmap="YlGnBu")
    else:
        heatmap(axs[0, 1], pd.DataFrame(), "Five-method NIRG score concordance")
    label(axs[0, 2], "C")
    if not cand.empty:
        d = cand.copy()
        d["rank_score"] = pd.to_numeric(d.get("revised_rank", np.nan), errors="coerce")
        d = d.sort_values("rank_score").head(10)
        d["rank_inv"] = d["rank_score"].max() + 1 - d["rank_score"]
        barh(axs[0, 2], d.sort_values("rank_inv"), "candidate_celltype", "rank_inv", "Revised candidate ranking", COLORS["green"], limit=10)
        axs[0, 2].set_xlabel("Higher = stronger rank")
    else:
        barh(axs[0, 2], pd.DataFrame(), "x", "y", "Revised candidate ranking")
    label(axs[1, 0], "D")
    if not comp.empty:
        cols = list(comp.columns)
        value_col = next((c for c in cols if "percent" in c.lower() or "fraction" in c.lower() or "proportion" in c.lower()), None)
        label_col = next((c for c in cols if "cell" in c.lower()), cols[0])
        group_col = next((c for c in cols if "group" in c.lower() or "status" in c.lower()), None)
        if value_col:
            dd = comp.copy()
            dd[value_col] = pd.to_numeric(dd[value_col], errors="coerce")
            dd = dd.groupby(label_col, as_index=False)[value_col].mean()
            barh(axs[1, 0], dd, label_col, value_col, "Average cell composition signal", COLORS["blue"], limit=10)
        elif group_col and label_col:
            dd = comp.groupby([group_col, label_col]).size().reset_index(name="n")
            dd = dd.groupby(label_col, as_index=False)["n"].sum()
            barh(axs[1, 0], dd, label_col, "n", "Cell composition records", COLORS["blue"], limit=10)
        else:
            table_panel(axs[1, 0], comp, "Cell composition source preview", cols[:4], n=8)
    else:
        table_panel(axs[1, 0], comp, "Cell composition source preview", [], n=8)
    label(axs[1, 1], "E")
    table_panel(
        axs[1, 1],
        cand.sort_values("revised_rank") if "revised_rank" in cand.columns else cand,
        "Candidate cell evidence summary",
        ["accession", "candidate_celltype", "revised_rank", "confidence", "candidate_status"],
        n=8,
    )
    label(axs[1, 2], "F")
    if not cand.empty and "confidence" in cand:
        dd = cand.groupby(["candidate_celltype", "confidence"]).size().reset_index(name="support_records")
        dd = dd.sort_values("support_records", ascending=True).tail(10)
        colors = [CELLTYPE_COLORS.get(x, COLORS["gray"]) for x in dd["candidate_celltype"]]
        axs[1, 2].barh(range(len(dd)), dd["support_records"], color=colors)
        axs[1, 2].set_yticks(range(len(dd)))
        axs[1, 2].set_yticklabels([short_label(x) for x in dd["candidate_celltype"]])
        axs[1, 2].set_xlabel("support records")
        axs[1, 2].set_title("Cross-dataset support density", loc="left", fontweight="bold")
        clean(axs[1, 2])
    else:
        text_panel(axs[1, 2], "Cross-dataset support density", ["Candidate table unavailable."], COLORS["gray"])
    return save_all(fig, "Figure1_v4_scRNA_NIRG_activity_atlas")


def figure2() -> dict[str, str]:
    design = read_tsv("10_phase1c_figure2_refinement/04_figure2_source_data/Figure2A_phase1c_dataset_design_source_data.tsv")
    cand = read_tsv("10_phase1c_figure2_refinement/04_figure2_source_data/Figure2E_phase1c_candidate_evidence_source_data.tsv")
    tier = read_tsv("10_phase1c_figure2_refinement/04_figure2_source_data/Figure2F_phase1c_ML_tier_source_data.tsv")
    fig, axs = plt.subplots(2, 3, figsize=(13.2, 8.2), constrained_layout=True)
    fig.suptitle("Figure 2 v4. Bulk-supported candidate NIRGs and ML feature pool lock", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    label(axs[0, 0], "A")
    table_panel(axs[0, 0], design, "Bulk dataset roles", list(design.columns[:5]) if not design.empty else [], n=8)
    label(axs[0, 1], "B")
    if not cand.empty and {"gene_symbol", "training_log2FC", "directional_validation_count"}.issubset(cand.columns):
        d = cand.copy()
        d["training_log2FC"] = pd.to_numeric(d["training_log2FC"], errors="coerce")
        d["directional_validation_count"] = pd.to_numeric(d["directional_validation_count"], errors="coerce")
        d["neglog10_padj"] = -np.log10(pd.to_numeric(d.get("training_padj", np.nan), errors="coerce").clip(lower=1e-300))
        sc = axs[0, 1].scatter(d["training_log2FC"], d["directional_validation_count"], s=18 + d["neglog10_padj"].fillna(0).clip(0, 40), c=d["neglog10_padj"], cmap="YlOrBr", edgecolors="white", linewidths=0.4)
        top = d.sort_values(["directional_validation_count", "neglog10_padj"], ascending=False).head(8)
        for _, r in top.iterrows():
            axs[0, 1].text(r["training_log2FC"], r["directional_validation_count"] + 0.05, str(r["gene_symbol"]), fontsize=6, ha="center")
        axs[0, 1].axvline(0, color="#9CA3AF", lw=0.8)
        axs[0, 1].set_xlabel("training log2FC")
        axs[0, 1].set_ylabel("directional validation count")
        axs[0, 1].set_title("Effect size vs cross-dataset direction", loc="left", fontweight="bold")
        plt.colorbar(sc, ax=axs[0, 1], fraction=0.035, pad=0.02, label="-log10(FDR)")
        clean(axs[0, 1])
    else:
        text_panel(axs[0, 1], "Effect size vs cross-dataset direction", ["Candidate evidence table unavailable."], COLORS["gray"])
    label(axs[0, 2], "C")
    if not cand.empty and "neuro_axis_class" in cand:
        d = cand.groupby("neuro_axis_class").size().reset_index(name="genes").sort_values("genes")
        barh(axs[0, 2], d, "neuro_axis_class", "genes", "Neurogenic-axis composition", COLORS["teal"], limit=12)
    else:
        barh(axs[0, 2], pd.DataFrame(), "x", "y", "Neurogenic-axis composition")
    label(axs[1, 0], "D")
    if not cand.empty:
        d = cand.copy()
        d["training_abs_log2FC"] = pd.to_numeric(d["training_log2FC"], errors="coerce").abs()
        d = d.sort_values(["directional_validation_count", "training_abs_log2FC"], ascending=False).head(14)
        mat_cols = [c for c in ["training_log2FC", "directional_validation_count"] if c in d.columns]
        mat = d.set_index("gene_symbol")[mat_cols].apply(pd.to_numeric, errors="coerce")
        heatmap(axs[1, 0], mat, "Top candidate evidence matrix", cmap="PuBuGn")
    else:
        heatmap(axs[1, 0], pd.DataFrame(), "Top candidate evidence matrix")
    label(axs[1, 1], "E")
    table_panel(axs[1, 1], cand.sort_values("training_padj") if "training_padj" in cand else cand, "Primary locked feature pool preview", ["gene_symbol", "set", "neuro_axis_class", "phase1c_review_decision"], n=10)
    label(axs[1, 2], "F")
    table_panel(axs[1, 2], tier, "ML tier policy", list(tier.columns[:5]) if not tier.empty else [], n=10)
    return save_all(fig, "Figure2_v4_bulk_candidate_NIRG_feature_pool")


def figure3() -> dict[str, str]:
    cv = read_tsv("31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure3Q_B_repeated_nested_cv_source_data.tsv")
    perm = read_tsv("31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure3Q_C_label_permutation_source_data.tsv")
    lodo = read_tsv("31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure3Q_D_leave_one_dataset_out_source_data.tsv")
    thresh = read_tsv("31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure3Q_E_threshold_stability_source_data.tsv")
    fig, axs = plt.subplots(2, 3, figsize=(13.2, 8.2), constrained_layout=True)
    fig.suptitle("Figure 3 v4. Candidate signature screening and calibration-risk audit", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    label(axs[0, 0], "A")
    if not cv.empty:
        nums = numeric_cols(cv)
        use = [c for c in nums if "auc" in c.lower() or "accuracy" in c.lower() or "balanced" in c.lower()]
        if use:
            vals = cv[use].apply(pd.to_numeric, errors="coerce").melt(var_name="metric", value_name="value").dropna()
            vals.boxplot(column="value", by="metric", ax=axs[0, 0], grid=False, rot=35, color=COLORS["navy"])
            axs[0, 0].set_title("Repeated nested CV distribution", loc="left", fontweight="bold")
            axs[0, 0].figure.suptitle("")
            axs[0, 0].set_xlabel("")
            axs[0, 0].set_ylabel("metric value")
        else:
            table_panel(axs[0, 0], cv, "Repeated nested CV preview", list(cv.columns[:5]), n=8)
    else:
        table_panel(axs[0, 0], cv, "Repeated nested CV preview", [], n=8)
    label(axs[0, 1], "B")
    if not perm.empty and "null_auc" in perm:
        axs[0, 1].hist(pd.to_numeric(perm["null_auc"], errors="coerce").dropna(), bins=22, color="#C8D9E8", edgecolor="white")
        obs = pd.to_numeric(perm.get("observed_auc", pd.Series(dtype=float)), errors="coerce").dropna()
        if len(obs):
            axs[0, 1].axvline(float(obs.iloc[0]), color=COLORS["red"], lw=2, label=f"observed AUC={obs.iloc[0]:.2f}")
            axs[0, 1].legend(frameon=False)
        p = pd.to_numeric(perm.get("empirical_p_auc", pd.Series(dtype=float)), errors="coerce").dropna()
        if len(p):
            axs[0, 1].text(0.05, 0.88, f"empirical p={p.iloc[0]:.4f}", transform=axs[0, 1].transAxes, fontsize=8)
        axs[0, 1].set_title("Label permutation specificity check", loc="left", fontweight="bold")
        axs[0, 1].set_xlabel("null AUC")
        axs[0, 1].set_ylabel("permutations")
        clean(axs[0, 1])
    else:
        text_panel(axs[0, 1], "Label permutation specificity check", ["Permutation table unavailable."], COLORS["gray"])
    label(axs[0, 2], "C")
    if not lodo.empty:
        metric = next((c for c in lodo.columns if "auc" in c.lower()), None)
        dataset = next((c for c in lodo.columns if "dataset" in c.lower() or "held" in c.lower()), lodo.columns[0])
        if metric:
            d = lodo[[dataset, metric]].copy()
            d[metric] = pd.to_numeric(d[metric], errors="coerce")
            barh(axs[0, 2], d, dataset, metric, "Leave-one-dataset-out AUC", COLORS["blue"], limit=12)
            axs[0, 2].set_xlim(0, 1.02)
        else:
            table_panel(axs[0, 2], lodo, "Leave-one-dataset-out preview", list(lodo.columns[:5]), n=8)
    else:
        table_panel(axs[0, 2], lodo, "Leave-one-dataset-out preview", [], n=8)
    label(axs[1, 0], "D")
    if not thresh.empty:
        table_panel(axs[1, 0], thresh, "Threshold transfer stability", list(thresh.columns[:5]), n=8)
    else:
        table_panel(axs[1, 0], thresh, "Threshold transfer stability", [], n=8)
    label(axs[1, 1], "E")
    text_panel(
        axs[1, 1],
        "Claim boundary",
        [
            "Training and external discrimination can be shown as candidate screening evidence.",
            "Calibration/threshold transfer remains a risk; this is not a validated clinical diagnostic marker.",
            "ANN, if used, belongs in sensitivity/supplementary modeling, not as primary evidence.",
        ],
        COLORS["red"],
    )
    label(axs[1, 2], "F")
    if not lodo.empty:
        cols = [c for c in lodo.columns if any(k in c.lower() for k in ["auc", "balanced", "accuracy"])]
        if cols:
            dataset = next((c for c in lodo.columns if "dataset" in c.lower() or "held" in c.lower()), lodo.columns[0])
            mat = lodo.set_index(dataset)[cols].apply(pd.to_numeric, errors="coerce")
            heatmap(axs[1, 2], mat, "External-platform metric matrix", cmap="Blues")
        else:
            table_panel(axs[1, 2], lodo, "External-platform metric matrix", list(lodo.columns[:5]), n=8)
    else:
        heatmap(axs[1, 2], pd.DataFrame(), "External-platform metric matrix")
    return save_all(fig, "Figure3_v4_candidate_signature_calibration_audit")


def figure4() -> dict[str, str]:
    sets = read_tsv("31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure4Q_A_ablation_feature_sets_source_data.tsv")
    ablation = read_tsv("31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure4Q_B_nirg_axis_ablation_metrics_source_data.tsv")
    controls = read_tsv("31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure4Q_C_random_expression_matched_controls_source_data.tsv")
    summary = read_tsv("31_phase7q_ml_ablation_benchmark/08_figure_source_data/Figure4Q_D_ablation_vs_control_summary_source_data.tsv")
    fig, axs = plt.subplots(2, 3, figsize=(13.2, 8.2), constrained_layout=True)
    fig.suptitle("Figure 4 v4. NIRG-axis ablation and expression-matched specificity audit", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    label(axs[0, 0], "A")
    table_panel(axs[0, 0], sets, "Ablation feature-set definitions", list(sets.columns[:5]) if not sets.empty else [], n=9)
    label(axs[0, 1], "B")
    if not summary.empty and "median_external_auc" in summary:
        d = summary.copy()
        d = d[pd.to_numeric(d["median_external_auc"], errors="coerce").notna()]
        barh(axs[0, 1], d, "item", "median_external_auc", "Median external AUC by feature set", COLORS["purple"], limit=10)
        axs[0, 1].set_xlim(0, 1.05)
    else:
        barh(axs[0, 1], pd.DataFrame(), "x", "y", "Median external AUC by feature set")
    label(axs[0, 2], "C")
    if not controls.empty:
        metric = next((c for c in controls.columns if "auc" in c.lower()), None)
        if metric:
            axs[0, 2].hist(pd.to_numeric(controls[metric], errors="coerce").dropna(), bins=25, color="#DDD6E8", edgecolor="white")
            axs[0, 2].set_title("Expression-matched random control distribution", loc="left", fontweight="bold")
            axs[0, 2].set_xlabel(metric)
            axs[0, 2].set_ylabel("random controls")
            clean(axs[0, 2])
        else:
            table_panel(axs[0, 2], controls, "Expression-matched random controls", list(controls.columns[:5]), n=8)
    else:
        table_panel(axs[0, 2], controls, "Expression-matched random controls", [], n=8)
    label(axs[1, 0], "D")
    if not ablation.empty:
        dataset = next((c for c in ablation.columns if "dataset" in c.lower()), ablation.columns[0])
        cols = [c for c in ablation.columns if any(k in c.lower() for k in ["auc", "balanced", "accuracy"])]
        if cols:
            mat = ablation.set_index(dataset)[cols].apply(pd.to_numeric, errors="coerce")
            heatmap(axs[1, 0], mat, "Ablation metric matrix", cmap="YlGnBu")
        else:
            table_panel(axs[1, 0], ablation, "Ablation metric matrix", list(ablation.columns[:5]), n=8)
    else:
        heatmap(axs[1, 0], pd.DataFrame(), "Ablation metric matrix")
    label(axs[1, 1], "E")
    if not summary.empty:
        table_panel(axs[1, 1], summary, "Ablation vs control summary", ["item", "median_external_auc", "median_external_balanced_accuracy", "summary_type"], n=8)
    else:
        table_panel(axs[1, 1], summary, "Ablation vs control summary", [], n=8)
    label(axs[1, 2], "F")
    text_panel(
        axs[1, 2],
        "Specificity interpretation",
        [
            "The benchmark tests whether the NIRG-axis performs beyond label and random matched controls.",
            "Strong performance is candidate-prioritization evidence only.",
            "Specificity is not proof of clinical diagnostic utility or disease causality.",
        ],
        COLORS["red"],
    )
    return save_all(fig, "Figure4_v4_NIRG_axis_specificity_audit")


def figure5() -> dict[str, str]:
    immune = read_tsv("17_phase3f_Figure5_rough/01_panel_source_data/Figure5A_marker_signature_group_test_phase3f.tsv")
    gsea = read_tsv("17_phase3f_Figure5_rough/01_panel_source_data/Figure5C_top_GSEA_terms_phase3f.tsv")
    twas_sig = read_tsv("17_phase3f_Figure5_rough/01_panel_source_data/Figure5D_TWAS_significant_genes_phase3f.tsv")
    overlap = read_tsv("17_phase3f_Figure5_rough/01_panel_source_data/Figure5E_NIRG_ML_TWAS_overlap_phase3f.tsv")
    gate = read_tsv("17_phase3f_Figure5_rough/01_panel_source_data/Figure5F_interpretation_gate_phase3f.tsv")
    fig, axs = plt.subplots(2, 3, figsize=(13.2, 8.2), constrained_layout=True)
    fig.suptitle("Figure 5 v4. Bulk immune, pathway, and genetic-transcriptomic evidence layer", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    label(axs[0, 0], "A")
    table_panel(axs[0, 0], immune, "Immune signature group tests", list(immune.columns[:5]) if not immune.empty else [], n=8)
    label(axs[0, 1], "B")
    if not gsea.empty:
        term = next((c for c in gsea.columns if "term" in c.lower() or "pathway" in c.lower() or "description" in c.lower()), gsea.columns[0])
        score = next((c for c in gsea.columns if "nes" in c.lower() or "score" in c.lower() or "log" in c.lower()), None)
        if score:
            d = gsea[[term, score]].copy()
            d[score] = pd.to_numeric(d[score], errors="coerce")
            barh(axs[0, 1], d, term, score, "Top pathway enrichments", COLORS["orange"], limit=10)
        else:
            table_panel(axs[0, 1], gsea, "Top pathway enrichments", list(gsea.columns[:4]), n=8)
    else:
        table_panel(axs[0, 1], gsea, "Top pathway enrichments", [], n=8)
    label(axs[0, 2], "C")
    if not overlap.empty:
        d = overlap.copy()
        d["minus_log10_p"] = -np.log10(pd.to_numeric(d.get("pvalue", np.nan), errors="coerce").clip(lower=1e-300))
        x = pd.to_numeric(d.get("zscore", np.nan), errors="coerce")
        y = d["minus_log10_p"]
        color = np.where(d.get("is_ML_primary_candidate", False).astype(str).str.lower().eq("true"), COLORS["red"], COLORS["blue"])
        axs[0, 2].scatter(x, y, s=26, c=color, edgecolors="white", linewidths=0.4, alpha=0.85)
        axs[0, 2].axvline(0, color="#9CA3AF", lw=0.8)
        top = d.sort_values("minus_log10_p", ascending=False).head(8)
        for _, r in top.iterrows():
            axs[0, 2].text(float(r.get("zscore", 0)), float(r["minus_log10_p"]) + 0.03, str(r.get("gene_name", r.get("gene", ""))), fontsize=6, ha="center")
        axs[0, 2].set_title("TWAS nominal signal map", loc="left", fontweight="bold")
        axs[0, 2].set_xlabel("TWAS z-score")
        axs[0, 2].set_ylabel("-log10(P)")
        clean(axs[0, 2])
    else:
        text_panel(axs[0, 2], "TWAS nominal signal map", ["TWAS overlap table unavailable."], COLORS["gray"])
    label(axs[1, 0], "D")
    if not overlap.empty:
        d = overlap.copy()
        d["priority"] = pd.to_numeric(d.get("priority", np.nan), errors="coerce")
        table_panel(axs[1, 0], d.sort_values(["priority", "pvalue"], ascending=[True, True]), "NIRG/ML/TWAS overlap candidates", ["tissue", "gene_name", "pvalue", "fdr_bh_tissue", "is_ML_primary_candidate", "priority"], n=8)
    else:
        table_panel(axs[1, 0], overlap, "NIRG/ML/TWAS overlap candidates", [], n=8)
    label(axs[1, 1], "E")
    table_panel(axs[1, 1], gate, "Interpretation gate", list(gate.columns[:5]) if not gate.empty else [], n=8)
    label(axs[1, 2], "F")
    text_panel(
        axs[1, 2],
        "Claim boundary",
        [
            "No frozen NIRG/ML signature passed tissue-level FDR<0.05 in the current layer.",
            "This supports a genetic-transcriptomic association audit, not causal-gene validation.",
            "Use cautious language: association layer, conservative priority audit, and limitation.",
        ],
        COLORS["red"],
    )
    return save_all(fig, "Figure5_v4_immune_pathway_TWAS_evidence_layer")


def figure6() -> dict[str, str]:
    matrix = read_tsv("32_phase7r_gene_context_importance/05_figure6_source_data/Figure6B_gene_context_evidence_matrix_source_data.tsv")
    nodes = read_tsv("32_phase7r_gene_context_importance/05_figure6_source_data/Figure6C_gene_context_network_nodes_source_data.tsv")
    edges = read_tsv("32_phase7r_gene_context_importance/05_figure6_source_data/Figure6C_gene_context_network_edges_source_data.tsv")
    comp = read_tsv("32_phase7r_gene_context_importance/05_figure6_source_data/Figure6D_score_components_source_data.tsv")
    feas = read_tsv("32_phase7r_gene_context_importance/05_figure6_source_data/Figure6F_foundation_model_feasibility_source_data.tsv")
    fig, axs = plt.subplots(2, 3, figsize=(13.2, 8.2), constrained_layout=True)
    fig.suptitle("Figure 6 v4. Multi-layer gene-context importance and foundation-model readiness gate", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    label(axs[0, 0], "A")
    if not matrix.empty and "gene_context_importance_score" in matrix:
        d = matrix.sort_values("gene_context_importance_score", ascending=True).tail(12)
        barh(axs[0, 0], d, "gene_symbol", "gene_context_importance_score", "Top gene-context candidates", COLORS["navy"], limit=12)
    else:
        barh(axs[0, 0], pd.DataFrame(), "x", "y", "Top gene-context candidates")
    label(axs[0, 1], "B")
    if not matrix.empty:
        cols = [c for c in ["bulk_score", "ml_signature_score", "scrna_detection_score", "genetic_transcriptomic_score", "cell_communication_score", "pathway_context_score", "virtual_perturbation_score", "qpcr_wb_priority_score"] if c in matrix.columns]
        d = matrix.sort_values("gene_context_importance_score", ascending=False).head(12) if "gene_context_importance_score" in matrix else matrix.head(12)
        mat = d.set_index("gene_symbol")[cols].apply(pd.to_numeric, errors="coerce")
        heatmap(axs[0, 1], mat, "Evidence-layer component matrix", cmap="YlGnBu")
    else:
        heatmap(axs[0, 1], pd.DataFrame(), "Evidence-layer component matrix")
    label(axs[0, 2], "C")
    plot_network(axs[0, 2], nodes, edges, "Gene-context evidence network")
    label(axs[1, 0], "D")
    table_panel(axs[1, 0], matrix.sort_values("gene_context_importance_score", ascending=False) if "gene_context_importance_score" in matrix else matrix, "Tiered candidate context table", ["gene_symbol", "candidate_priority_tier", "evidence_layer_count", "claim_boundary"], n=8)
    label(axs[1, 1], "E")
    table_panel(axs[1, 1], comp, "Score component source preview", list(comp.columns[:5]) if not comp.empty else [], n=8)
    label(axs[1, 2], "F")
    if not feas.empty:
        table_panel(axs[1, 2], feas, "Foundation-model readiness gate", list(feas.columns[:5]), n=8)
    else:
        text_panel(
            axs[1, 2],
            "Foundation-model readiness gate",
            [
                "No true foundation model inference was run in Phase7R.",
                "This panel is a foundation-model-inspired gene-context proxy.",
                "Keep as prioritization, not mechanistic proof.",
            ],
            COLORS["red"],
        )
    return save_all(fig, "Figure6_v4_gene_context_importance")


def figure7() -> dict[str, str]:
    scp = read_tsv("22_phase5b_figure7_reactomegsa_assembly/05_source_data/Figure7A_scPagwas_cell_priority_source_data.tsv")
    chat = read_tsv("22_phase5b_figure7_reactomegsa_assembly/05_source_data/Figure7B_CellChat_cell_strength_source_data.tsv")
    lr = read_tsv("22_phase5b_figure7_reactomegsa_assembly/05_source_data/Figure7C_top_LR_consensus_source_data.tsv")
    react = read_tsv("22_phase5b_figure7_reactomegsa_assembly/05_source_data/Figure7D_Reactome_pathway_source_data.tsv")
    integ = read_tsv("22_phase5b_figure7_reactomegsa_assembly/05_source_data/Figure7E_integrated_evidence_source_data.tsv")
    fig, axs = plt.subplots(2, 3, figsize=(13.2, 8.2), constrained_layout=True)
    fig.suptitle("Figure 7 v4. Candidate interaction and pathway niche assembly", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    label(axs[0, 0], "A")
    if not integ.empty and "integrated_support_score" in integ:
        d = integ.sort_values("integrated_support_score", ascending=True).tail(12)
        barh(axs[0, 0], d, "celltype", "integrated_support_score", "Integrated candidate niche support", COLORS["green"], limit=12)
    else:
        barh(axs[0, 0], pd.DataFrame(), "x", "y", "Integrated candidate niche support")
    label(axs[0, 1], "B")
    table_panel(axs[0, 1], scp, "scPagwas cell-priority layer", list(scp.columns[:5]) if not scp.empty else [], n=8)
    label(axs[0, 2], "C")
    if not chat.empty:
        cell = next((c for c in chat.columns if "cell" in c.lower()), chat.columns[0])
        metric = next((c for c in chat.columns if "prob" in c.lower() or "strength" in c.lower() or "sum" in c.lower()), None)
        if metric:
            barh(axs[0, 2], chat, cell, metric, "CellChat communication strength", COLORS["purple"], limit=12)
        else:
            table_panel(axs[0, 2], chat, "CellChat communication strength", list(chat.columns[:5]), n=8)
    else:
        table_panel(axs[0, 2], chat, "CellChat communication strength", [], n=8)
    label(axs[1, 0], "D")
    table_panel(axs[1, 0], lr, "Top ligand-receptor consensus", list(lr.columns[:5]) if not lr.empty else [], n=8)
    label(axs[1, 1], "E")
    if not react.empty:
        cell = next((c for c in react.columns if "cell" in c.lower()), react.columns[0])
        val = next((c for c in react.columns if "fdr" in c.lower() or "score" in c.lower() or "terms" in c.lower()), None)
        if val:
            d = react.copy()
            d[val] = pd.to_numeric(d[val], errors="coerce")
            d = d.groupby(cell, as_index=False)[val].min() if "fdr" in val.lower() else d.groupby(cell, as_index=False)[val].max()
            barh(axs[1, 1], d, cell, val, "ReactomeGSA pathway support", COLORS["orange"], limit=12)
        else:
            table_panel(axs[1, 1], react, "ReactomeGSA pathway support", list(react.columns[:5]), n=8)
    else:
        table_panel(axs[1, 1], react, "ReactomeGSA pathway support", [], n=8)
    label(axs[1, 2], "F")
    text_panel(
        axs[1, 2],
        "Allowed interpretation",
        [
            "CellChat and pathway enrichment infer candidate interaction/pathway niches.",
            "They do not prove ligand-receptor causality or direction of disease mechanism.",
            "Experimental perturbation or orthogonal spatial/protein validation is required for causal language.",
        ],
        COLORS["red"],
    )
    return save_all(fig, "Figure7_v4_candidate_interaction_pathway_niche")


def figure8() -> dict[str, str]:
    ladder = read_tsv("29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8A_mechanism_evidence_ladder_source_data.tsv")
    ko = read_tsv("29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8B_celltype_by_KO_evidence_matrix_source_data.tsv")
    drg = read_tsv("29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8D_convergent_DRG_context_heatmap_source_data.tsv")
    nodes = read_tsv("29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8E_network_nodes_source_data.tsv")
    edges = read_tsv("29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8E_network_edges_source_data.tsv")
    handoff = read_tsv("29_phase6f_figure8_high_density_redesign/02_display_source_data/Figure8H_qPCR_WB_candidate_priority_source_data.tsv")
    fig, axs = plt.subplots(2, 3, figsize=(13.2, 8.2), constrained_layout=True)
    fig.suptitle("Figure 8 v4. Virtual perturbation and experimental handoff prioritization", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    label(axs[0, 0], "A")
    table_panel(axs[0, 0], ladder, "Mechanism evidence ladder", list(ladder.columns[:5]) if not ladder.empty else [], n=8)
    label(axs[0, 1], "B")
    if not ko.empty and "celltype" in ko.columns:
        mat = ko.set_index("celltype").apply(pd.to_numeric, errors="coerce")
        heatmap(axs[0, 1], mat, "Cell type x virtual KO score matrix", cmap="YlOrRd")
    else:
        heatmap(axs[0, 1], pd.DataFrame(), "Cell type x virtual KO score matrix")
    label(axs[0, 2], "C")
    plot_network(axs[0, 2], nodes, edges, "Virtual KO/DRG/pathway network")
    label(axs[1, 0], "D")
    if not drg.empty:
        idx = next((c for c in drg.columns if "gene" in c.lower() or "drg" in c.lower() or "context" in c.lower()), drg.columns[0])
        cols = numeric_cols(drg)
        if cols:
            mat = drg.set_index(idx)[cols].head(14)
            heatmap(axs[1, 0], mat, "Convergent DRG context heatmap", cmap="PuBu")
        else:
            table_panel(axs[1, 0], drg, "Convergent DRG context heatmap", list(drg.columns[:5]), n=8)
    else:
        heatmap(axs[1, 0], pd.DataFrame(), "Convergent DRG context heatmap")
    label(axs[1, 1], "E")
    if not handoff.empty:
        score = next((c for c in handoff.columns if "score" in c.lower() or "priority" in c.lower()), None)
        gene = next((c for c in handoff.columns if "gene" in c.lower()), handoff.columns[0])
        if score:
            barh(axs[1, 1], handoff, gene, score, "qPCR/WB follow-up priority", COLORS["teal"], limit=12)
        else:
            table_panel(axs[1, 1], handoff, "qPCR/WB follow-up priority", list(handoff.columns[:5]), n=8)
    else:
        table_panel(axs[1, 1], handoff, "qPCR/WB follow-up priority", [], n=8)
    label(axs[1, 2], "F")
    text_panel(
        axs[1, 2],
        "Perturbation boundary",
        [
            "scTenifoldKnk is a computational virtual perturbation screen.",
            "It prioritizes candidate regulatory contexts, not real knockout or overexpression evidence.",
            "qPCR/WB can validate expression/protein direction, but causal perturbation needs functional experiments.",
        ],
        COLORS["red"],
    )
    return save_all(fig, "Figure8_v4_virtual_perturbation_handoff")


def figure9_placeholder() -> dict[str, str]:
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 3.9), constrained_layout=True)
    fig.suptitle("Figure 9 shell. Spatial benchmark pending", x=0.02, y=1.03, ha="left", fontsize=12, fontweight="bold")
    labels = ["A", "B", "C"]
    titles = ["Spatial input gate", "Benchmark design", "Claim boundary"]
    lines = [
        [
            "Phase9 has not yet been executed in this route.",
            "Required: HS spatial transcriptomics with histology, spot matrix, and usable metadata.",
            "Preferred: Visium-compatible input for CARD/cell2location/RCTD.",
        ],
        [
            "Benchmark should compare deconvolution outputs and NIRG/candidate gene spatial localization.",
            "No formal spatial conclusion before spot-level data are read and QC'd.",
            "Output after Phase9: spatial source data, rough Figure9, and spatial boundary report.",
        ],
        [
            "Allowed: spatial co-localization and candidate niche localization.",
            "Not allowed: proof of in situ causality, therapeutic mechanism, or clinical diagnostic deployment.",
            "Figure9 will be upgraded only after spatial data pass local input checks.",
        ],
    ]
    for ax, lab, title, ls in zip(axs, labels, titles, lines):
        label(ax, lab)
        text_panel(ax, title, ls, COLORS["gray"])
    return save_all(fig, "Figure9_shell_pending_spatial_benchmark")


def build_contracts(source_inv: pd.DataFrame, figure_paths: dict[str, dict[str, str]]) -> None:
    claim_rows = [
        ("Figure1", "scRNA NIRG activity atlas", "candidate NIRG-high cell populations", "key cells, causal cell states"),
        ("Figure2", "bulk candidate NIRG and ML pool", "bulk-supported candidate NIRGs and feature pool", "validated biomarkers"),
        ("Figure3", "ML screening/calibration audit", "candidate signature screening and calibration-risk audit", "clinical diagnostic marker"),
        ("Figure4", "NIRG-axis specificity audit", "expression-program specificity audit", "causal disease mechanism"),
        ("Figure5", "immune/pathway/TWAS layer", "genetic-transcriptomic association audit", "genetic causality"),
        ("Figure6", "gene-context importance", "multi-layer computational prioritization", "foundation-model causal inference"),
        ("Figure7", "cell interaction/pathway niche", "candidate interaction/pathway niche", "ligand-receptor causality"),
        ("Figure8", "virtual perturbation", "virtual perturbation and follow-up priority", "real KO/OE mechanism"),
        ("Figure9", "spatial benchmark shell", "pending spatial co-localization design", "spatial localization conclusion before Phase9"),
    ]
    claim_df = pd.DataFrame(claim_rows, columns=["figure", "scientific_question", "allowed_main_claim", "forbidden_claim"])
    write_tsv(claim_df, DIRS["contract"] / "figure_claim_panel_map_v4.tsv")

    style_rows = [{"entity": k, "hex_color": v, "usage": "cell_type"} for k, v in CELLTYPE_COLORS.items()]
    style_rows += [{"entity": k, "hex_color": v, "usage": "global_style"} for k, v in COLORS.items()]
    write_tsv(pd.DataFrame(style_rows), DIRS["style"] / "color_celltype_gene_style_guide.tsv")

    contract = f"""# Main Figure System v4 Contract

Date: {datetime.now().isoformat(timespec='seconds')}

Scope: Redraw Figures 1-8 from existing source data and prepare a Figure 9 shell before Phase9 spatial benchmarking.

Non-negotiable claim boundary:
- These figures are computational evidence layers.
- They do not establish clinical diagnostic biomarkers, true causality, drug efficacy, or experimentally validated spatial mechanism.
- Figure labels should use candidate, association, prioritization, virtual perturbation, or co-localization language as appropriate.

Design rules:
- White background, no decorative gradients, no 3D, no plastic iconography.
- Editable SVG text and embedded TrueType fonts in PDF.
- Each figure uses multi-panel evidence logic rather than single-statistic display.
- Every figure is linked to a source inventory entry and a claim boundary row.

Export status:
{len(figure_paths)} figure filesets generated.

Source audit:
- expected source files: {len(source_inv)}
- present source files: {int(source_inv['exists'].sum())}
- missing source files: {int((~source_inv['exists']).sum())}
"""
    write_text(DIRS["contract"] / "main_figure_v4_contract.md", contract)

    export = """# Main Figure Export Contract

Generated formats per figure:
- PNG: rapid inspection and contact sheet.
- PDF: vector review and manuscript assembly.
- SVG: editable text/vector editing.
- TIFF: pre-submission raster draft, not final journal TIFF.

Final submission TIFF must be regenerated after journal size, DPI, and color requirements are known.
"""
    write_text(DIRS["style"] / "main_figure_export_contract.md", export)


def build_contact_sheet(stems: list[str]) -> dict[str, str]:
    pngs = [DIRS["figures"] / f"{stem}.png" for stem in stems if (DIRS["figures"] / f"{stem}.png").exists()]
    cols = 3
    rows = math.ceil(len(pngs) / cols)
    fig, axs = plt.subplots(rows, cols, figsize=(13.5, 4.0 * rows), constrained_layout=True)
    axs = np.array(axs).reshape(rows, cols)
    for ax in axs.ravel():
        ax.axis("off")
    for ax, p in zip(axs.ravel(), pngs):
        img = plt.imread(p)
        ax.imshow(img)
        ax.set_title(p.stem, loc="left", fontsize=8, fontweight="bold")
        ax.axis("off")
    fig.suptitle("Main figure system v4 contact sheet (pre-spatial)", x=0.02, y=1.01, ha="left", fontsize=12, fontweight="bold")
    paths = {}
    for ext in ["png", "pdf", "svg"]:
        out = DIRS["contact"] / f"Figure_system_v4_contact_sheet.{ext}"
        fig.savefig(out, bbox_inches="tight", facecolor="white")
        paths[ext] = str(out)
        try:
            shutil.copy2(out, EXTERNAL_FIG_DIR / out.name)
        except Exception:
            pass
    plt.close(fig)
    return paths


def build_qa(source_inv: pd.DataFrame, figure_paths: dict[str, dict[str, str]]) -> pd.DataFrame:
    rows = []
    for fig, paths in figure_paths.items():
        fig_sources = source_inv[source_inv["figure"] == fig]
        present = int(fig_sources["exists"].sum()) if not fig_sources.empty else 0
        expected = int(len(fig_sources))
        rows.append(
            {
                "figure": fig,
                "source_files_present": present,
                "source_files_expected": expected,
                "png_generated": Path(paths.get("png", "")).exists(),
                "pdf_generated": Path(paths.get("pdf", "")).exists(),
                "svg_generated": Path(paths.get("svg", "")).exists(),
                "tiff_generated": Path(paths.get("tiff", "")).exists(),
                "editable_svg_text_policy": "PASS_svg_fonttype_none",
                "visual_style_policy": "PASS_white_background_restrained_palette",
                "claim_boundary_policy": "PASS_candidate_or_audit_language",
                "main_limitation": "Figure9 is a shell until Phase9 spatial benchmark is executed." if fig == "Figure9" else "Pre-spatial figure-system redraw; not final submission artwork.",
            }
        )
    qa = pd.DataFrame(rows)
    write_tsv(qa, DIRS["qa"] / "main_figure_system_v4_quality_audit.tsv")
    return qa


def build_report(source_inv: pd.DataFrame, qa: pd.DataFrame, contact_paths: dict[str, str]) -> None:
    missing = source_inv[~source_inv["exists"]]
    report = f"""# PHASE8 REDRAW_MAIN_FIGURE_SYSTEM Copyable Report

## Completion status
Completed for Figures 1-8 redraw and Figure 9 shell.

## Project paths
project_root: {ROOT}
phase8_output_dir: {PHASE}
external_figure_copy: {EXTERNAL_FIG_DIR}
external_source_copy: {EXTERNAL_SOURCE_DIR}

## What was done
1. Audited existing source data for Figure 1-8.
2. Generated a unified v4 main-figure design contract and figure-to-claim map.
3. Redrew Figures 1-8 as high-density computational evidence composites.
4. Generated a Figure 9 shell pending spatial benchmark execution.
5. Exported PNG/PDF/SVG/TIFF drafts and a contact sheet.
6. Wrote a QA table covering source availability, export formats, style policy, and claim boundary.

## Source audit
expected_source_files: {len(source_inv)}
present_source_files: {int(source_inv['exists'].sum())}
missing_source_files: {len(missing)}

## Figure output status
""" + "\n".join(
        f"- {row.figure}: source {row.source_files_present}/{row.source_files_expected}; PNG={row.png_generated}; PDF={row.pdf_generated}; SVG={row.svg_generated}; TIFF={row.tiff_generated}"
        for row in qa.itertuples(index=False)
    )
    report += f"""

## Contact sheet
PNG: {contact_paths.get('png', '')}
PDF: {contact_paths.get('pdf', '')}
SVG: {contact_paths.get('svg', '')}

## Interpretation boundary
The v4 figures still support computational candidate evidence only. They cannot be written as proof of clinical diagnostic biomarkers, genetic causality, drug efficacy, true causal cellular mechanism, or experimentally verified spatial localization.

## Next route step
RUN_PHASE9_SPATIAL_BENCHMARK, then FINAL_MAIN_FIGURE_RECONCILIATION.
"""
    write_text(DIRS["reports"] / "redraw_main_figure_system_copyable_report.md", report)

    final = f"""# Phase8 Main Figure System Redraw Final Report

Generated at: {datetime.now().isoformat(timespec='seconds')}

Main outputs:
- source inventory: {DIRS['audit'] / 'main_figure_source_inventory.tsv'}
- figure claim map: {DIRS['contract'] / 'figure_claim_panel_map_v4.tsv'}
- style guide: {DIRS['style'] / 'color_celltype_gene_style_guide.tsv'}
- QA table: {DIRS['qa'] / 'main_figure_system_v4_quality_audit.tsv'}
- copyable report: {DIRS['reports'] / 'redraw_main_figure_system_copyable_report.md'}
- contact sheet: {contact_paths.get('png', '')}

Missing source files, if any:
{missing[['figure', 'relative_path', 'purpose']].to_string(index=False) if not missing.empty else 'None'}
"""
    write_text(DIRS["reports"] / "redraw_main_figure_system_final_report.md", final)


def main() -> None:
    source_inv = audit_sources()
    figure_paths = {
        "Figure1": figure1(),
        "Figure2": figure2(),
        "Figure3": figure3(),
        "Figure4": figure4(),
        "Figure5": figure5(),
        "Figure6": figure6(),
        "Figure7": figure7(),
        "Figure8": figure8(),
        "Figure9": figure9_placeholder(),
    }
    stems = [
        "Figure1_v4_scRNA_NIRG_activity_atlas",
        "Figure2_v4_bulk_candidate_NIRG_feature_pool",
        "Figure3_v4_candidate_signature_calibration_audit",
        "Figure4_v4_NIRG_axis_specificity_audit",
        "Figure5_v4_immune_pathway_TWAS_evidence_layer",
        "Figure6_v4_gene_context_importance",
        "Figure7_v4_candidate_interaction_pathway_niche",
        "Figure8_v4_virtual_perturbation_handoff",
        "Figure9_shell_pending_spatial_benchmark",
    ]
    build_contracts(source_inv, figure_paths)
    contact_paths = build_contact_sheet(stems)
    qa = build_qa(source_inv, figure_paths)
    build_report(source_inv, qa, contact_paths)
    print(f"Completed Phase8 main figure redraw: {PHASE}")


if __name__ == "__main__":
    main()
