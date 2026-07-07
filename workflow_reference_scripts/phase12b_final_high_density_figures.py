from __future__ import annotations

import gzip
import math
import shutil
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch
import networkx as nx
import numpy as np
import pandas as pd
import seaborn as sns
from PIL import Image, ImageDraw

try:
    from adjustText import adjust_text
except Exception:  # pragma: no cover - optional layout helper
    adjust_text = None


PROJECT_ROOT = Path(__file__).resolve().parents[2]
PHASE_DIR = Path(__file__).resolve().parents[1]
SOURCE_ROOT = Path("G:/BioData_5T/HS_neurogenic_inflammation_multiomics_project/03_figure_source_data")
RAW_SPATIAL = Path("G:/BioData_5T/HS_neurogenic_inflammation_multiomics_project/00_raw_data/spatial/GSE249729/extracted")
NIRG_SOURCE = PROJECT_ROOT / "07_phase0b_dataset_lock/05_NIRG_gene_set/NIRG_candidate_gene_sources.tsv"
DATA_ROOT = Path("G:/BioData_5T/HS_neurogenic_inflammation_multiomics_project")
REMOTE_PHASE_DIR = DATA_ROOT / "05_reports" / PHASE_DIR.name
OUT = PHASE_DIR / "02_final_high_density_figures"
REPORTS = PHASE_DIR / "04_reports"
TABLES = PHASE_DIR / "03_tables"

FIG_W, FIG_H = 12.8, 8.4
FIG1_W, FIG1_H = 15.8, 8.8
OKABE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442"]


def ensure_dirs() -> None:
    for p in [OUT, OUT / "contact_sheet", REPORTS, TABLES, PHASE_DIR / "01_plan", PHASE_DIR / "99_logs"]:
        p.mkdir(parents=True, exist_ok=True)


def read_tsv(rel: str) -> pd.DataFrame:
    return pd.read_csv(SOURCE_ROOT / rel, sep="\t")


def label(x, n=32) -> str:
    s = str(x).replace("_", " ")
    return s if len(s) <= n else s[: n - 1] + "."


def short_tissue_label(x) -> str:
    s = str(x)
    mapping = {
        "Cells_Cultured_fibroblasts": "Cultured\nfibroblasts",
        "Skin_Not_Sun_Exposed_Suprapubic": "Skin not sun\nsuprapubic",
        "Skin_Sun_Exposed_Lower_leg": "Skin sun\nlower leg",
        "Whole_Blood": "Whole\nblood",
    }
    if s in mapping:
        return mapping[s]
    return label(s, 18)


def evidence_component_label(x) -> str:
    mapping = {
        "bulk_score": "Bulk",
        "ml_signature_score": "ML\nsignature",
        "scrna_detection_score": "scRNA\ndetection",
        "genetic_transcriptomic_score": "TWAS",
        "cell_communication_score": "Cell\ncomm.",
        "pathway_context_score": "Pathway",
        "virtual_perturbation_score": "vKO",
        "qpcr_wb_priority_score": "qPCR/WB",
    }
    return mapping.get(str(x), label(x, 14))


def source_support_label(x) -> str:
    mapping = {
        "curated_database_and_literature": "Database /\nliterature",
        "manual_seed_keyword": "Seed\nkeyword",
        "Manual_seed": "Manual\nseed",
        "Curated_db_lit": "Curated\ndb/lit",
        "GO": "GO",
        "Reactome": "Reactome",
        "KEGG": "KEGG",
        "MSigDB": "MSigDB",
        "GeneCards": "GeneCards",
        "HPA": "HPA",
        "PubMed": "PubMed",
        "UniProt": "UniProt",
    }
    return mapping.get(str(x), label(x, 16))


def short_cell_label(x) -> str:
    mapping = {
        "fibroblasts": "Fib",
        "mast_cells": "Mast",
        "melanocytes": "Mel",
        "macrophages_monocytes": "Mac",
        "T_cells_NK": "T/NK",
        "B_cells_plasma": "B/P",
        "endothelial_cells": "Endo",
        "smooth_muscle_pericytes": "SM/P",
        "keratinocytes": "Kera",
        "dendritic_cells": "DC",
        "neutrophils": "Neu",
        "schwann_glial": "Schw",
    }
    return mapping.get(str(x), label(x, 9))


def display_cell_label(x) -> str:
    mapping = {
        "smooth_muscle_pericytes": "SM/pericytes",
        "macrophages_monocytes": "Mac/mono",
        "endothelial_cells": "Endothelial",
        "schwann_glial": "Schwann/glial",
        "dendritic_cells": "DC",
        "T_cells_NK": "T/NK",
        "B_cells_plasma": "B/plasma",
    }
    return mapping.get(str(x), str(x).replace("_", " "))


def horizontal_ticklabels(ax, axis="x", fontsize=7, pad=2) -> None:
    ax.tick_params(axis=axis, labelsize=fontsize, pad=pad)
    labels = ax.get_xticklabels() if axis == "x" else ax.get_yticklabels()
    for tick in labels:
        tick.set_rotation(0)
        tick.set_ha("center" if axis == "x" else "right")
        tick.set_va("top" if axis == "x" else "center")


def repel_texts(ax, texts, lim=250) -> None:
    if not texts:
        return
    if adjust_text is None:
        return
    adjust_text(
        texts,
        ax=ax,
        lim=lim,
        force_text=(0.12, 0.22),
        force_static=(0.08, 0.12),
        expand=(1.05, 1.2),
        arrowprops={"arrowstyle": "-", "color": "#555555", "lw": 0.35, "alpha": 0.55},
    )


def panel(ax, letter: str) -> None:
    ax.text(-0.08, 1.06, letter, transform=ax.transAxes, fontweight="bold", fontsize=13, ha="left", va="top")


def style(ax, grid=False) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    # Final manuscript figures use a pure white plotting field.
    ax.grid(False)
    ax.set_axisbelow(False)


def heat(ax, data, title, cmap="viridis", center=None, cbar=True) -> None:
    sns.heatmap(data, ax=ax, cmap=cmap, center=center, linewidths=0.2, linecolor="white", cbar=cbar, cbar_kws={"shrink": 0.55, "pad": 0.01})
    ax.set_title(title, loc="left", fontweight="bold", fontsize=10)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(labelsize=7)
    horizontal_ticklabels(ax, "x", fontsize=6.2, pad=2)


def save(fig, stem: str) -> dict[str, str]:
    # Manuscript figure captions carry panel descriptions; exported panels keep
    # only panel letters plus data labels, axes and legends.
    for ax in fig.axes:
        for loc in ("left", "center", "right"):
            ax.set_title("", loc=loc)
        for title_artist in (ax.title, ax._left_title, ax._right_title):
            title_artist.set_visible(False)
    paths = {}
    for ext in ["png", "pdf", "svg", "tiff"]:
        p = OUT / f"{stem}.{ext}"
        kwargs = {"bbox_inches": "tight", "facecolor": "white"}
        if ext == "png":
            kwargs["dpi"] = 260
        if ext == "tiff":
            kwargs["dpi"] = 600
            kwargs["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(p, **kwargs)
        paths[ext] = str(p)
    plt.close(fig)
    return paths


def draw_network(ax, nodes: pd.DataFrame, edges: pd.DataFrame, title: str, max_edges=90) -> None:
    g = nx.Graph()
    nodes = nodes.copy()
    edges = edges.copy()
    if "score" not in nodes.columns:
        nodes["score"] = 1
    for _, r in nodes.iterrows():
        g.add_node(str(r["node"]), node_type=str(r.get("node_type", "node")), score=float(r.get("score", 1) or 1))
    if "weight" in edges.columns:
        edges = edges.sort_values("weight", ascending=False).head(max_edges)
    for _, r in edges.iterrows():
        s, t = str(r["source"]), str(r["target"])
        if s in g and t in g:
            g.add_edge(s, t, weight=float(r.get("weight", 1) or 1))
    if not g.nodes:
        ax.text(0.5, 0.5, "No network source data", ha="center", va="center")
        ax.axis("off")
        return
    pos = nx.spring_layout(g, seed=12, k=0.95 / math.sqrt(max(g.number_of_nodes(), 1)), iterations=90, weight="weight")
    colors = {"gene": "#0072B2", "evidence_layer": "#D55E00", "context": "#009E73", "drg": "#999999", "celltype": "#CC79A7", "pathway": "#E69F00", "node": "#666"}
    weights = np.array([d.get("weight", 1) for _, _, d in g.edges(data=True)], dtype=float)
    widths = 0.4 + 3.0 * (weights - weights.min()) / (weights.max() - weights.min() + 1e-9) if len(weights) else []
    nx.draw_networkx_edges(g, pos, ax=ax, edge_color="#7f8c8d", alpha=0.22, width=widths)
    for typ, col in colors.items():
        nodelist = [n for n, d in g.nodes(data=True) if d.get("node_type", "node") == typ]
        if nodelist:
            sizes = [80 + 380 * min(float(g.nodes[n].get("score", 1)), 2) for n in nodelist]
            nx.draw_networkx_nodes(g, pos, nodelist=nodelist, node_color=col, node_size=sizes, edgecolors="white", linewidths=0.5, alpha=0.9, ax=ax)
    top = sorted(g.nodes, key=lambda n: g.degree(n), reverse=True)[:16]
    nx.draw_networkx_labels(g, pos, labels={n: label(n, 18) for n in top}, font_size=6, ax=ax)
    ax.set_title(title, loc="left", fontweight="bold", fontsize=10)
    ax.axis("off")


def draw_context_drg_bipartite(ax, nodes: pd.DataFrame, edges: pd.DataFrame, title: str, max_contexts=8, max_drgs=10, max_edges_per_context=3) -> None:
    nodes = nodes.copy()
    edges = edges.copy()
    if nodes.empty or edges.empty:
        ax.text(0.5, 0.5, "No network source data", ha="center", va="center")
        ax.axis("off")
        return
    score_col = "score" if "score" in nodes.columns else "evidence_score"
    context_nodes = nodes[nodes["node_type"].eq("context")].copy()
    context_nodes[score_col] = pd.to_numeric(context_nodes[score_col], errors="coerce").fillna(0)
    context_keep = context_nodes.sort_values(score_col, ascending=False).head(max_contexts)["node"].tolist()
    ee = edges[edges["source"].isin(context_keep)].copy()
    ee["weight"] = pd.to_numeric(ee["weight"], errors="coerce").fillna(0)
    drg_keep = ee.groupby("target")["weight"].sum().sort_values(ascending=False).head(max_drgs).index.tolist()
    ee = ee[ee["target"].isin(drg_keep)].sort_values("weight", ascending=False)
    ee = ee.sort_values(["source", "weight"], ascending=[True, False]).groupby("source", as_index=False).head(max_edges_per_context)
    if ee.empty:
        ax.text(0.5, 0.5, "No filtered network edges", ha="center", va="center")
        ax.axis("off")
        return

    context_order = (
        nodes[nodes["node"].isin(context_keep)]
        .set_index("node")[score_col]
        .reindex(context_keep)
        .sort_values(ascending=False)
        .index.tolist()
    )
    drg_order = ee.groupby("target")["weight"].sum().sort_values(ascending=False).index.tolist()
    y_left = {n: y for n, y in zip(context_order, np.linspace(0.88, 0.12, len(context_order)))}
    y_right = {n: y for n, y in zip(drg_order, np.linspace(0.88, 0.12, len(drg_order)))}
    x_left, x_right = 0.12, 0.84
    w_min, w_max = ee["weight"].min(), ee["weight"].max()

    for _, r in ee.iterrows():
        s, t = r["source"], r["target"]
        y0, y1 = y_left[s], y_right[t]
        weight_norm = (r["weight"] - w_min) / (w_max - w_min + 1e-9)
        verts = [(x_left + 0.035, y0), (0.38, y0), (0.58, y1), (x_right - 0.035, y1)]
        path = MplPath(verts, [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
        patch = PathPatch(path, facecolor="none", edgecolor="#6f8fa6", lw=0.55 + 2.35 * weight_norm, alpha=0.20 + 0.34 * weight_norm, zorder=1)
        ax.add_patch(patch)

    ctx_scores = nodes.set_index("node").reindex(context_order)[score_col].fillna(0)
    ctx_sizes = 85 + 235 * (ctx_scores - ctx_scores.min()) / (ctx_scores.max() - ctx_scores.min() + 1e-9)
    drg_weights = ee.groupby("target")["weight"].sum().reindex(drg_order)
    drg_sizes = 70 + 205 * (drg_weights - drg_weights.min()) / (drg_weights.max() - drg_weights.min() + 1e-9)
    ax.scatter([x_left] * len(context_order), [y_left[n] for n in context_order], s=ctx_sizes, c="#009E73", edgecolor="white", linewidth=0.8, zorder=3)
    ax.scatter([x_right] * len(drg_order), [y_right[n] for n in drg_order], s=drg_sizes, c="#D55E00", edgecolor="white", linewidth=0.8, zorder=3)

    for n in context_order:
        ax.text(x_left - 0.035, y_left[n], n.replace(" | ", "\n"), ha="right", va="center", fontsize=6.4, color="#222222")
    for n in drg_order:
        ax.text(x_right + 0.035, y_right[n], n, ha="left", va="center", fontsize=6.5, color="#222222")
    ax.text(x_left, 0.985, "KO context", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax.text(x_right, 0.985, "Predicted DRGs", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax.text(0.5, 0.02, "edge width = predicted DRG weight; node size = context/DRG support", ha="center", va="bottom", fontsize=6.2, color="#555555")
    ax.set_title(title, loc="left", fontweight="bold", fontsize=10)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.04)
    ax.axis("off")


def figure1():
    a = read_tsv("Figure1/Figure1A_source_data.tsv")
    d = read_tsv("Figure1/Figure1D_source_data.tsv")
    i = read_tsv("Figure1/Figure1I_source_data.tsv")
    g = read_tsv("Figure1/Figure1G_source_data.tsv")
    sample = a.sample(min(13000, len(a)), random_state=1)
    fig = plt.figure(figsize=(FIG1_W, FIG1_H), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, width_ratios=[1.15, 1.2, 1.85])

    ax = fig.add_subplot(gs[0, 0])
    cts = sorted(sample.final_celltype.dropna().unique())
    pal = dict(zip(cts, sns.color_palette("tab20", len(cts))))
    for ct in cts:
        dd = sample[sample.final_celltype == ct]
        ax.scatter(dd.UMAP1, dd.UMAP2, s=2, color=pal[ct], alpha=0.65, rasterized=True)
    ax.set_title("Single-cell atlas", loc="left", fontweight="bold", fontsize=10)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    style(ax)
    panel(ax, "A")

    ax = fig.add_subplot(gs[0, 1])
    sc = ax.scatter(sample.UMAP1, sample.UMAP2, c=sample.core_integrated_zmean, s=2, cmap="magma", alpha=0.78, rasterized=True)
    ax.set_title("NIRG core activity on UMAP", loc="left", fontweight="bold", fontsize=10)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    style(ax)
    plt.colorbar(sc, ax=ax, shrink=0.62, pad=0.01)
    panel(ax, "B")

    ax = fig.add_subplot(gs[:, 2])
    genes = ["CXCR4", "IL4R", "EDN1", "VEGFA", "STAT3", "CALCRL", "TRPV1", "TRPA1", "TAC1", "TACR1", "IL31RA", "OSMR"]
    cells = i.sort_values(["rank_core", "rank_extended"]).final_celltype.drop_duplicates().head(9).tolist()
    dd = d[d.gene_symbol.isin(genes) & d.final_celltype.isin(cells)].groupby(["gene_symbol", "final_celltype"], as_index=False).agg(expr=("mean_logexpr", "mean"), pct=("pct_detected", "mean"))
    dd["gene_symbol"] = pd.Categorical(dd.gene_symbol, [x for x in genes if x in set(dd.gene_symbol)], ordered=True)
    dd["final_celltype"] = pd.Categorical(dd.final_celltype, [x for x in cells if x in set(dd.final_celltype)], ordered=True)
    dd = dd.sort_values(["final_celltype", "gene_symbol"])
    sc = ax.scatter(dd.gene_symbol.cat.codes, dd.final_celltype.cat.codes, c=dd.expr, s=12 + 180 * dd.pct / max(dd.pct.max(), 1), cmap="viridis", edgecolor="white", lw=0.3)
    ax.set_xticks(range(len(dd.gene_symbol.cat.categories)))
    ax.set_xticklabels(dd.gene_symbol.cat.categories, fontsize=6.4)
    horizontal_ticklabels(ax, "x", fontsize=6.4, pad=2)
    ax.set_yticks(range(len(dd.final_celltype.cat.categories)))
    ax.set_yticklabels([label(x, 25) for x in dd.final_celltype.cat.categories], fontsize=7)
    ax.set_xlim(-0.55, len(dd.gene_symbol.cat.categories) - 0.45)
    ax.set_title("NIRG expression dotplot in candidate cell populations", loc="left", fontweight="bold", fontsize=10)
    plt.colorbar(sc, ax=ax, shrink=0.56, pad=0.01)
    panel(ax, "C")

    ax = fig.add_subplot(gs[1, 0])
    top = i.sort_values("rank_core").final_celltype.drop_duplicates().head(6).tolist()
    vv = g[g.final_celltype.isin(top)].sample(min(6500, len(g[g.final_celltype.isin(top)])), random_state=2)
    sns.violinplot(data=vv, y="final_celltype", x="core_integrated_zmean", hue="group", inner="quartile", linewidth=0.5, palette="Set2", ax=ax)
    ax.legend(frameon=False, fontsize=7, loc="lower right")
    ax.set_title("Score distributions by group", loc="left", fontweight="bold", fontsize=10)
    ax.set_xlabel("core NIRG z-score")
    ax.set_ylabel("")
    style(ax, True)
    panel(ax, "D")

    ax = fig.add_subplot(gs[1, 1])
    cand = i.sort_values("rank_core").head(20)
    sc = ax.scatter(cand.accession, cand.final_celltype, c=cand.core_score_mean, s=35 + 0.12 * cand.cells, cmap="mako", edgecolor="white")
    horizontal_ticklabels(ax, "x", fontsize=7, pad=2)
    ax.margins(x=0.12)
    ax.set_title("Cross-dataset candidate-cell evidence", loc="left", fontweight="bold", fontsize=10)
    ax.set_xlabel("")
    ax.set_ylabel("")
    plt.colorbar(sc, ax=ax, shrink=0.55, pad=0.01)
    style(ax, True)
    panel(ax, "E")
    return save(fig, "Figure1_finalHD_scRNA_NIRG_activity_atlas")


def figure2():
    volc = read_tsv("Figure2_phase1c_refined/Figure2C_phase1c_training_volcano_source_data.tsv")
    direction = read_tsv("Figure2_phase1c_refined/Figure2D_phase1c_cross_dataset_direction_source_data.tsv")
    evid = read_tsv("Figure2_phase1c_refined/Figure2E_phase1c_candidate_evidence_source_data.tsv")
    fig = plt.figure(figsize=(15.2, 8.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.42, 1], height_ratios=[1, 1.06])
    ax = fig.add_subplot(gs[:, 0])
    volc["cap"] = volc.neglog10padj.replace([np.inf, -np.inf], np.nan).fillna(0).clip(upper=65)
    is_nirg = volc.is_NIRG.fillna(False).astype(bool)
    is_ml = volc.is_primary_ml.fillna(False).astype(bool)
    ax.scatter(volc.log2FoldChange, volc.cap, s=3, c="#d0d0d0", alpha=0.24, rasterized=True, label="all tested genes")
    evid_for_labels = evid.copy()
    evid_for_labels["mlog10_padj"] = -np.log10(evid_for_labels.training_padj.clip(lower=1e-300))
    primary_labels = (
        evid_for_labels[
            evid_for_labels.phase1c_review_decision.eq("ML_PRIMARY_LOCKED")
            & ((evid_for_labels.training_log2FC >= 2.0) | (evid_for_labels.mlog10_padj >= 8.0))
        ]
        .sort_values(["directional_validation_count", "mlog10_padj", "training_log2FC"], ascending=[False, False, False])
        .head(18)
        .gene_symbol.tolist()
    )
    nirg_only_labels = (
        volc.loc[is_nirg & ~is_ml]
        .assign(abs_lfc=lambda x: x.log2FoldChange.abs())
        .loc[lambda x: x.cap >= 2.3]
        .sort_values(["cap", "abs_lfc"], ascending=False)
        .head(4)
        .gene_symbol.tolist()
    )
    label_genes = list(dict.fromkeys(primary_labels + nirg_only_labels))
    labeled = volc.gene_symbol.isin(label_genes)
    labeled_nirg_only = labeled & is_nirg & ~is_ml
    labeled_ml = labeled & is_ml
    ax.scatter(volc.loc[labeled_nirg_only, "log2FoldChange"], volc.loc[labeled_nirg_only, "cap"], s=21, c="#0072B2", alpha=0.9, label="labeled NIRG-only candidate", zorder=3)
    ax.scatter(volc.loc[labeled_ml, "log2FoldChange"], volc.loc[labeled_ml, "cap"], s=28, c="#D55E00", alpha=0.94, label="labeled ML/NIRG overlap", zorder=3)
    texts = []
    for _, r in volc[volc.gene_symbol.isin(label_genes)].drop_duplicates("gene_symbol").iterrows():
        color = "#8c4a00" if bool(r.is_primary_ml) else "#005f91"
        texts.append(ax.text(r.log2FoldChange, min(r.cap + 0.7, 65.7), r.gene_symbol, fontsize=6.6, ha="center", va="bottom", color=color))
    repel_texts(ax, texts)
    ax.axvline(1, color="#999", ls="--", lw=0.6)
    ax.axvline(-1, color="#999", ls="--", lw=0.6)
    ax.set_xlabel("training log2 fold-change")
    ax.set_ylabel("-log10 adjusted P, capped")
    ax.set_title("Bulk transcriptome landscape with NIRG/ML candidates", loc="left", fontweight="bold", fontsize=10)
    ax.text(0.985, 0.025, "colored points are labeled highlights; full candidate list is shown in B-C", transform=ax.transAxes, ha="right", va="bottom", fontsize=6.3, color="#555555")
    ax.legend(frameon=False, fontsize=7.6, loc="upper right")
    style(ax, True)
    panel(ax, "A")

    ax = fig.add_subplot(gs[0, 1])
    cols = [c for c in direction.columns if c.endswith("_log2FC") or c == "training_log2FC"]
    top = evid.sort_values(["directional_validation_count", "training_log2FC"], ascending=False).head(24).gene_symbol
    hm = direction[direction.gene_symbol.isin(top)].set_index("gene_symbol")[cols]
    hm.columns = [c.replace("_log2FC", "").replace("_pair", "").replace("training", "train") for c in hm.columns]
    heat(ax, hm, "Cross-cohort directionality", "RdBu_r", 0)
    panel(ax, "B")

    ax = fig.add_subplot(gs[1, 1])
    dd = evid.sort_values(["directional_validation_count", "training_log2FC", "training_padj"], ascending=[False, False, True]).head(24).copy()
    dd["priority_rank"] = np.arange(1, len(dd) + 1)
    dd["ypos"] = np.arange(len(dd))[::-1]
    dd["mlog10_padj"] = -np.log10(dd.training_padj.clip(lower=1e-300))
    for _, r in dd.iterrows():
        ax.hlines(r.ypos, 0, r.training_log2FC, color="#d7d7d7", lw=0.55, zorder=0)
    sc = ax.scatter(dd.training_log2FC, dd.ypos, c=dd.mlog10_padj, s=38 + 28 * dd.directional_validation_count, cmap="flare", edgecolor="white", linewidth=0.45, zorder=2)
    ax.set_yticks(dd.ypos)
    ax.set_yticklabels(dd.gene_symbol, fontsize=6.6)
    ax.axvline(0, color="#888", lw=0.5)
    ax.set_xlabel("training log2FC")
    ax.set_ylabel("candidate genes ranked by support")
    ax.set_title("Ranked candidate evidence landscape", loc="left", fontweight="bold", fontsize=10)
    support_counts = sorted(dd.directional_validation_count.dropna().unique())
    if len(support_counts) == 1:
        ax.text(0.985, 0.025, f"support datasets = {int(support_counts[0])} for displayed genes", transform=ax.transAxes, ha="right", va="bottom", fontsize=6.4, color="#555555")
    cbar = plt.colorbar(sc, ax=ax, shrink=0.62, pad=0.01)
    cbar.set_label("-log10 adjusted P", fontsize=7)
    style(ax, True)
    panel(ax, "C")
    return save(fig, "Figure2_finalHD_bulk_candidate_NIRG_feature_pool")


def figure3():
    roc = read_tsv("Figure3_phase2a_ML/Figure3C_signature_roc_source_data.tsv")
    metrics = read_tsv("Figure3S_batch_aware_signature_repair/Figure3S_D_metrics_source_data.tsv")
    preds = read_tsv("Figure3S_batch_aware_signature_repair/Figure3S_E_predictions_source_data.tsv")
    perm = read_tsv("Figure3Q_ML_ablation_benchmark/Figure3Q_C_label_permutation_source_data.tsv")
    fig = plt.figure(figsize=(FIG_W, FIG_H), constrained_layout=True)
    gs = fig.add_gridspec(2, 2)
    ax = fig.add_subplot(gs[0, 0])
    for (_, dataset), dd in roc.groupby(["model", "dataset"]):
        ax.plot(dd.fpr, dd.tpr, lw=2, label=label(dataset, 24))
    ax.plot([0, 1], [0, 1], color="#aaa", ls="--", lw=0.8)
    ax.set_xlabel("false positive rate")
    ax.set_ylabel("true positive rate")
    ax.set_title("Candidate signature ROC", loc="left", fontweight="bold", fontsize=10)
    ax.legend(frameon=False, fontsize=7)
    style(ax, True)
    panel(ax, "A")

    ax = fig.add_subplot(gs[0, 1])
    mm = metrics[(metrics.method == "strict_robust_logistic") & (metrics.signature == "original20_phase2a")].set_index("dataset")[["auc", "balanced_accuracy", "brier_score", "ece_5bin"]]
    heat(ax, mm.sort_values("auc", ascending=False), "External metric and calibration-risk matrix", "mako")
    panel(ax, "B")

    ax = fig.add_subplot(gs[1, 0])
    pr = preds[(preds.method == "strict_robust_logistic") & (preds.signature == "original20_phase2a")]
    pr = pr.sample(min(1800, len(pr)), random_state=3)
    sns.boxplot(data=pr, y="dataset", x="predicted_probability", hue="label_name", fliersize=0.8, linewidth=0.6, palette=sns.color_palette("tab10", pr.label_name.nunique()), ax=ax)
    ax.set_xlabel("predicted probability")
    ax.set_ylabel("")
    ax.set_title("Prediction separation by dataset", loc="left", fontweight="bold", fontsize=10)
    ax.legend(frameon=False, fontsize=7)
    style(ax, True)
    panel(ax, "C")

    ax = fig.add_subplot(gs[1, 1])
    auc_cols = [c for c in perm.columns if "auc" in c.lower()]
    col = auc_cols[0] if auc_cols else perm.select_dtypes("number").columns[0]
    ax.hist(perm[col].dropna(), bins=34, color="#c6dbef", edgecolor="white")
    obs = metrics.auc.max()
    ax.axvline(obs, color="#D55E00", lw=2, label="observed max AUC")
    ax.set_xlabel(col)
    ax.set_ylabel("permutations")
    ax.set_title("Label-permutation null", loc="left", fontweight="bold", fontsize=10)
    ax.legend(frameon=False, fontsize=7)
    style(ax, True)
    panel(ax, "D")
    return save(fig, "Figure3_finalHD_candidate_signature_calibration_audit")


def figure4():
    met = read_tsv("Figure4Q_NIRG_axis_ablation/Figure4Q_B_nirg_axis_ablation_metrics_source_data.tsv")
    null = read_tsv("Figure4Q_NIRG_axis_ablation/Figure4Q_C_random_expression_matched_controls_source_data.tsv")
    fig = plt.figure(figsize=(FIG_W, FIG_H), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.05, 1])
    ax = fig.add_subplot(gs[0, 0])
    hm = met.pivot_table(index="feature_set", columns="dataset", values="auc", aggfunc="mean")
    heat(ax, hm, "Ablation AUC by dataset", "viridis")
    panel(ax, "A")

    ax = fig.add_subplot(gs[0, 1])
    ax.hist(null.legacy_external_mean_auc.dropna(), bins=36, color="#d9eaf7", edgecolor="white")
    for i, (name, v) in enumerate(met.groupby("feature_set").auc.mean().sort_values(ascending=False).head(5).items()):
        ax.axvline(v, color=OKABE[i], lw=1.5, label=label(name, 18))
    ax.set_xlabel("legacy external mean AUC")
    ax.set_ylabel("matched controls")
    ax.set_title("Expression-matched null distribution", loc="left", fontweight="bold", fontsize=10)
    ax.legend(frameon=False, fontsize=6)
    style(ax, True)
    panel(ax, "B")

    ax = fig.add_subplot(gs[0, 2])
    dd = met.groupby(["feature_set", "gene_n"], as_index=False).agg(mean_auc=("auc", "mean"), mean_bacc=("balanced_accuracy", "mean"))
    sc = ax.scatter(dd.gene_n, dd.mean_auc, c=dd.mean_bacc, s=95, cmap="mako", edgecolor="white")
    for _, r in dd.sort_values("mean_auc", ascending=False).head(8).iterrows():
        ax.text(r.gene_n, r.mean_auc + 0.006, label(r.feature_set, 16), fontsize=6, ha="center")
    ax.set_xlabel("genes in feature set")
    ax.set_ylabel("mean AUC")
    ax.set_title("Feature-set size versus robustness", loc="left", fontweight="bold", fontsize=10)
    plt.colorbar(sc, ax=ax, shrink=0.55, pad=0.01)
    style(ax, True)
    panel(ax, "C")
    return save(fig, "Figure4_finalHD_NIRG_axis_specificity_audit")


def figure5():
    gsea = read_tsv("Figure5/Figure5D_preranked_GSEA_hallmark_reactome_source_data.tsv")
    twas = read_tsv("Figure5/Figure5_TWAS_all_tissues_source_data.tsv")
    overlap = read_tsv("Figure5/Figure5E_NIRG_ML_TWAS_overlap_phase3f.tsv")
    fig = plt.figure(figsize=(FIG_W, FIG_H), constrained_layout=True)
    gs = fig.add_gridspec(2, 2)
    ax = fig.add_subplot(gs[:, 0])
    dd = gsea.sort_values(["FDR q-val", "NES"], ascending=[True, False]).head(24).copy()
    dd["term"] = dd.Term.str.replace("HALLMARK_", "", regex=False).str.replace("REACTOME_", "", regex=False).str.replace("_", " ").str.title()
    dd["mlog"] = -np.log10(dd["FDR q-val"].clip(lower=1e-300))
    dd["Gene-set source"] = dd["gene_set_collection"].map({"reactome": "Reactome", "hallmark": "Hallmark"}).fillna(dd["gene_set_collection"])
    source_palette = {"Reactome": "#66c2a5", "Hallmark": "#fc8d62"}
    sns.scatterplot(data=dd, y="term", x="NES", size="mlog", hue="Gene-set source", sizes=(45, 360), palette=source_palette, legend=False, ax=ax)
    ax.set_xlabel("normalized enrichment score")
    ax.set_ylabel("")
    ax.set_title("Pathway enrichment landscape", loc="left", fontweight="bold", fontsize=10)
    ax.legend(
        handles=[
            Line2D([0], [0], marker="o", color="none", label="Reactome", markerfacecolor=source_palette["Reactome"], markeredgecolor="none", markersize=6.5),
            Line2D([0], [0], marker="o", color="none", label="Hallmark", markerfacecolor=source_palette["Hallmark"], markeredgecolor="none", markersize=6.5),
            Line2D([0], [0], marker="o", color="none", label="higher -log10(FDR)", markerfacecolor="#333333", markeredgecolor="none", markersize=7.5),
        ],
        title="Gene-set source / point size",
        frameon=False,
        fontsize=7,
        title_fontsize=7.2,
        loc="upper left",
    )
    style(ax, True)
    panel(ax, "A")

    ax = fig.add_subplot(gs[0, 1])
    twas["mlogp"] = -np.log10(twas.pvalue.clip(lower=1e-300))
    tissues = twas.groupby("tissue").mlogp.max().sort_values(ascending=False).head(9).index
    top = twas[twas.tissue.isin(tissues)].sort_values("mlogp", ascending=False).head(1300)
    ymap = {t: i for i, t in enumerate(tissues)}
    sc = ax.scatter(top.zscore, top.tissue.map(ymap), c=top.mlogp, s=7, cmap="rocket_r", alpha=0.75, rasterized=True)
    ax.set_yticks(range(len(tissues)))
    ax.set_yticklabels([label(t, 24) for t in tissues], fontsize=7)
    ax.axvline(0, color="#999", lw=0.6)
    ax.set_xlabel("TWAS z-score")
    ax.set_title("Genetic-transcriptomic association audit", loc="left", fontweight="bold", fontsize=10)
    plt.colorbar(sc, ax=ax, shrink=0.55, pad=0.01)
    style(ax, True)
    panel(ax, "B")

    ax = fig.add_subplot(gs[1, 1])
    topg = overlap.groupby("gene_name").pvalue.min().sort_values().head(18).index
    hm = overlap[overlap.gene_name.isin(topg)].pivot_table(index="gene_name", columns="tissue", values="zscore", aggfunc="mean").fillna(0)
    hm = hm.rename(columns={c: short_tissue_label(c) for c in hm.columns})
    heat(ax, hm, "NIRG/ML overlap genes with nominal TWAS support", "RdBu_r", 0)
    panel(ax, "C")
    return save(fig, "Figure5_finalHD_immune_pathway_TWAS_evidence_layer")


def database_prior_matrix(top_genes: list[str]) -> pd.DataFrame:
    if not NIRG_SOURCE.exists():
        return pd.DataFrame(index=top_genes)
    src = pd.read_csv(NIRG_SOURCE, sep="\t")
    gene_col = "gene_symbol"
    src = src[src[gene_col].isin(top_genes)].copy()
    if src.empty:
        return pd.DataFrame(index=top_genes)
    records = []
    vocab = ["PubMed", "KEGG", "Reactome", "UniProt", "MSigDB", "GO", "GeneCards", "HPA"]
    for _, r in src.iterrows():
        text = " ".join(str(r.get(c, "")) for c in ["source_type", "source_name", "evidence_keyword", "reason"])
        gene = str(r[gene_col])
        if "manual_seed_keyword" in text:
            records.append({"gene_symbol": gene, "source": "Manual_seed"})
        hit = False
        for token in vocab:
            if token.lower() in text.lower():
                records.append({"gene_symbol": gene, "source": token})
                hit = True
        if "curated_database_and_literature" in text and not hit:
            records.append({"gene_symbol": gene, "source": "Curated_db_lit"})
    if not records:
        return pd.DataFrame(index=top_genes)
    rec = pd.DataFrame(records).drop_duplicates()
    mat = pd.crosstab(rec["gene_symbol"], rec["source"]).reindex(top_genes).fillna(0)
    preferred = ["PubMed", "KEGG", "Reactome", "UniProt", "MSigDB", "GO", "GeneCards", "HPA", "Curated_db_lit", "Manual_seed"]
    keep = [c for c in preferred if c in mat.columns and mat[c].sum() > 0]
    return (mat[keep] > 0).astype(int)


def figure6():
    mat = read_tsv("Figure6_Phase7R_gene_context_importance/Figure6B_gene_context_evidence_matrix_source_data.tsv")
    top_genes = mat.sort_values("gene_context_importance_score", ascending=False).head(18).gene_symbol.tolist()
    fig = plt.figure(figsize=(14.3, 8.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.08, 1.22], height_ratios=[1.03, 0.97])
    ax = fig.add_subplot(gs[:, 0])
    rank = mat.sort_values("gene_context_importance_score", ascending=False).head(28).iloc[::-1].copy()
    ax.hlines(rank.gene_symbol, 0, rank.gene_context_importance_score, color="#c8c8c8", lw=1.0)
    sc = ax.scatter(
        rank.gene_context_importance_score,
        rank.gene_symbol,
        c=rank.evidence_layer_count,
        s=50 + 20 * rank.directional_validation_count.fillna(0),
        cmap="mako",
        edgecolor="white",
        lw=0.4,
    )
    ax.set_xlabel("integrated gene-context importance")
    ax.set_ylabel("")
    ax.set_title("Prioritized gene-context landscape", loc="left", fontweight="bold", fontsize=10)
    plt.colorbar(sc, ax=ax, shrink=0.55, pad=0.01, label="evidence layers")
    style(ax, True)
    panel(ax, "A")

    ax = fig.add_subplot(gs[0, 1])
    score_cols = ["bulk_score", "ml_signature_score", "scrna_detection_score", "genetic_transcriptomic_score", "cell_communication_score", "pathway_context_score", "virtual_perturbation_score", "qpcr_wb_priority_score"]
    hm = mat[mat.gene_symbol.isin(top_genes)].set_index("gene_symbol")[score_cols].fillna(0)
    hm = hm.reindex(top_genes)
    hm.columns = [evidence_component_label(c) for c in score_cols]
    sns.heatmap(
        hm,
        ax=ax,
        cmap=sns.color_palette("YlGnBu", as_cmap=True),
        vmin=0,
        vmax=1,
        linewidths=0.35,
        linecolor="#f2f2f2",
        cbar=True,
        cbar_kws={"label": "scaled evidence score", "shrink": 0.6, "pad": 0.01},
    )
    ax.set_title("Evidence-component matrix", loc="left", fontweight="bold", fontsize=10)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=0, ha="center", fontsize=6.2)
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=7)
    ax.tick_params(axis="x", pad=3, length=0)
    ax.tick_params(axis="y", length=0)
    panel(ax, "B")

    ax = fig.add_subplot(gs[1, 1])
    db = database_prior_matrix(top_genes)
    if db.empty:
        ax.text(0.5, 0.5, "No local database-source table found", ha="center", va="center")
        ax.axis("off")
    else:
        db = db.reindex(top_genes).fillna(0)
        cols = list(db.columns)
        for y, gene in enumerate(db.index):
            for x, col in enumerate(cols):
                present = float(db.loc[gene, col]) > 0
                ax.scatter(
                    x,
                    y,
                    s=74 if present else 22,
                    marker="o",
                    facecolor="#2f6f9f" if present else "white",
                    edgecolor="#2f6f9f" if present else "#c8c8c8",
                    linewidth=0.8,
                    zorder=3,
                )
        ax.set_xlim(-0.55, len(cols) - 0.45)
        ax.set_ylim(len(db.index) - 0.5, -0.5)
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels([source_support_label(c) for c in cols], fontsize=6.8)
        ax.set_yticks(range(len(db.index)))
        ax.set_yticklabels(db.index, fontsize=7)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_title("Frozen NIRG source support", loc="left", fontweight="bold", fontsize=10)
        ax.set_axisbelow(True)
        ax.grid(True, axis="y", color="#eeeeee", lw=0.45)
        for x in np.arange(-0.5, len(cols) + 0.5, 1):
            ax.axvline(x, color="#f0f0f0", lw=0.5, zorder=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.tick_params(axis="x", length=0, pad=3)
        ax.tick_params(axis="y", length=0)
        ax.legend(
            handles=[
                Line2D([0], [0], marker="o", color="none", markerfacecolor="#2f6f9f", markeredgecolor="#2f6f9f", label="source present", markersize=6),
                Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor="#c8c8c8", label="not recorded", markersize=5),
            ],
            frameon=False,
            fontsize=6.5,
            loc="upper right",
        )
    panel(ax, "C")
    return save(fig, "Figure6_finalHD_gene_context_importance_with_database_support")


def figure7():
    strength = read_tsv("Phase5_CellChat/Figure7_CellChat_total_strength_heatmap_source_data.tsv")
    lr = read_tsv("Phase5B_Figure7/Figure7C_top_LR_consensus_source_data.tsv")
    react = read_tsv("Phase5B_Figure7/Figure7D_Reactome_pathway_source_data.tsv")
    integ = read_tsv("Phase5B_Figure7/Figure7E_integrated_evidence_source_data.tsv")
    fig = plt.figure(figsize=(14.4, 8.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.45], height_ratios=[1, 0.9])
    ax = fig.add_subplot(gs[0, 0])
    s = strength.copy()
    dataset_cols = [c for c in s.columns if c != "cell_type"]
    for c in dataset_cols:
        s[c] = pd.to_numeric(s[c], errors="coerce")
    order_y = s.assign(row_mean=s[dataset_cols].mean(axis=1, skipna=True)).sort_values("row_mean", ascending=False).cell_type.tolist()
    hm = s.set_index("cell_type").reindex(order_y)[dataset_cols]
    mask = hm.isna()
    cmap = sns.color_palette("mako_r", as_cmap=True)
    cmap.set_bad("#f1f1f1")
    sns.heatmap(
        hm,
        ax=ax,
        cmap=cmap,
        mask=mask,
        linewidths=0.45,
        linecolor="#ffffff",
        cbar=True,
        cbar_kws={"label": "total strength", "shrink": 0.62, "pad": 0.01},
    )
    ax.set_xticks(np.arange(len(dataset_cols)) + 0.5)
    ax.set_xticklabels(dataset_cols, fontsize=7, rotation=0, ha="center")
    ax.set_yticks(np.arange(len(order_y)) + 0.5)
    ax.set_yticklabels([display_cell_label(x) for x in order_y], fontsize=7, rotation=0)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_title("Total CellChat communication strength", loc="left", fontweight="bold", fontsize=10)
    ax.text(0.99, 1.035, "gray = not detected", transform=ax.transAxes, ha="right", va="bottom", fontsize=6.2, color="#666666")
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0)
    ax.set_facecolor("#f1f1f1")
    panel(ax, "A")

    ax = fig.add_subplot(gs[:, 1])
    top_lr = lr.sort_values(["datasets_n", "mean_prob"], ascending=False).head(34).copy()
    top_lr["cell_pair"] = top_lr["source"].map(short_cell_label) + "->" + top_lr["target"].map(short_cell_label)
    top_lr["lr"] = top_lr["ligand"].astype(str) + "-" + top_lr["receptor"].astype(str)
    order_y = top_lr.groupby("lr").mean_prob.max().sort_values(ascending=True).index.tolist()
    order_x = top_lr.groupby("cell_pair").mean_prob.max().sort_values(ascending=False).index.tolist()
    top_lr["y"] = pd.Categorical(top_lr["lr"], order_y, ordered=True).codes
    top_lr["x"] = pd.Categorical(top_lr["cell_pair"], order_x, ordered=True).codes
    sc = ax.scatter(
        top_lr["x"],
        top_lr["y"],
        c=top_lr["mean_prob"],
        s=36 + 46 * top_lr["datasets_n"],
        cmap=sns.color_palette("viridis", as_cmap=True),
        edgecolor="white",
        lw=0.4,
    )
    ax.set_xticks(range(len(order_x)))
    ax.set_xticklabels(order_x, fontsize=6.4)
    horizontal_ticklabels(ax, "x", fontsize=6.4, pad=3)
    ax.set_yticks(range(len(order_y)))
    ax.set_yticklabels(order_y, fontsize=7)
    ax.set_xlim(-0.55, len(order_x) - 0.45)
    ax.set_ylim(-0.55, len(order_y) - 0.45)
    ax.set_title("Replicated ligand-receptor routes", loc="left", fontweight="bold", fontsize=10)
    ax.set_xlabel("source -> target cell route")
    ax.set_ylabel("")
    plt.colorbar(sc, ax=ax, shrink=0.55, pad=0.01, label="mean communication probability")
    ax.text(0.99, 0.015, "dot size = replicated datasets", transform=ax.transAxes, ha="right", va="bottom", fontsize=6.3, color="#555555")
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0)
    ax.set_facecolor("white")
    panel(ax, "B")

    ax = fig.add_subplot(gs[1, 0])
    dd = integ.sort_values("integrated_support_score", ascending=False).head(12).iloc[::-1]
    dd["cell_label"] = dd.celltype.map(display_cell_label)
    ax.hlines(dd.cell_label, 0, dd.integrated_support_score, color="#bdbdbd")
    ax.scatter(dd.integrated_support_score, dd.cell_label, s=70 + 30 * dd.cellchat_datasets_n.fillna(0), c=dd.reactome_replicated_fdr05_terms_n.fillna(0), cmap="crest", edgecolor="white")
    ax.set_xlabel("integrated support score")
    ax.set_title("Integrated interaction/pathway niche support", loc="left", fontweight="bold", fontsize=10)
    style(ax, True)
    panel(ax, "C")
    return save(fig, "Figure7_finalHD_candidate_interaction_pathway_niche")


def figure8():
    ko = read_tsv("Figure8_Phase6F_high_density/Figure8B_celltype_by_KO_evidence_matrix_source_data.tsv")
    edges = read_tsv("Figure8_Phase6F_high_density/Figure8E_high_density_network_edges.tsv")
    nodes = read_tsv("Figure8_Phase6F_high_density/Figure8E_high_density_network_nodes.tsv").rename(columns={"evidence_score": "score"})
    qpcr = read_tsv("Figure8_Phase6F_high_density/Figure8H_qPCR_WB_candidate_priority_source_data.tsv")
    fig = plt.figure(figsize=(14.8, 8.4), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[0.95, 1.75, 1])
    ax = fig.add_subplot(gs[0, 0])
    heat(ax, ko.set_index("celltype"), "Virtual perturbation score matrix", "YlOrRd")
    panel(ax, "A")

    ax = fig.add_subplot(gs[0, 1])
    draw_context_drg_bipartite(ax, nodes[["node", "node_type", "score"]], edges[["source", "target", "weight"]], "Focused virtual KO to predicted DRG network")
    panel(ax, "B")

    ax = fig.add_subplot(gs[0, 2])
    q = qpcr.sort_values("evidence_score", ascending=False).head(14).iloc[::-1]
    ax.hlines(q.context, 0, q.evidence_score, color="#bdbdbd")
    ax.scatter(q.evidence_score, q.context, c=q.sig_DRG_scaled, s=90, cmap="magma", edgecolor="white")
    ax.set_xlabel("evidence score")
    ax.set_title("qPCR/WB handoff priority", loc="left", fontweight="bold", fontsize=10)
    style(ax, True)
    panel(ax, "C")
    return save(fig, "Figure8_finalHD_virtual_perturbation_handoff")


def load_histology(sample: str):
    mapping = {"HS1": "GSM7962127_HS1_tissue_hires_image.png.gz", "HS2": "GSM7962128_HS2_tissue_hires_image.png.gz", "Normal1": "GSM7962129_Normal1_tissue_hires_image.png.gz"}
    p = RAW_SPATIAL / mapping[sample]
    with gzip.open(p, "rb") as f:
        return Image.open(f).convert("RGB")


def spatial(ax, data, value, title, cmap="magma", hist=True):
    d = data.dropna(subset=["x", "y", value])
    if hist and d.sample_id.nunique() == 1:
        img = load_histology(str(d.sample_id.iloc[0]))
        ax.imshow(img, extent=[0, img.width, img.height, 0], alpha=0.72)
    sc = ax.scatter(d.x, d.y, c=d[value], s=5, cmap=cmap, alpha=0.78, linewidth=0, rasterized=True)
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines[:].set_visible(False)
    ax.set_title(title, loc="left", fontweight="bold", fontsize=10)
    plt.colorbar(sc, ax=ax, shrink=0.55, pad=0.01)


def figure9():
    long = read_tsv("Figure9B_formal_deconvolution/phase9b_consensus_with_spatial_scores_long.tsv")
    coloc = read_tsv("Figure9B_formal_deconvolution/phase9b_NIRG_celltype_colocalization.tsv")
    spots = long.drop_duplicates(["sample_id", "spot_id"])[["sample_id", "spot_id", "group", "x", "y", "NIRG_core_score"]]
    ker = long[long.celltype.str.lower().str.contains("keratin", na=False)][["sample_id", "spot_id", "consensus_proportion"]].rename(columns={"consensus_proportion": "keratinocyte_prop"})
    spots = spots.merge(ker, on=["sample_id", "spot_id"], how="left")
    fig = plt.figure(figsize=(FIG_W, FIG_H), constrained_layout=True)
    gs = fig.add_gridspec(2, 3)
    for j, s in enumerate(["HS1", "HS2", "Normal1"]):
        ax = fig.add_subplot(gs[0, j])
        spatial(ax, spots[spots.sample_id == s], "NIRG_core_score", f"{s}: NIRG core score", "magma")
        panel(ax, chr(ord("A") + j))
    ax = fig.add_subplot(gs[1, 0])
    spatial(ax, spots[spots.sample_id == "HS1"], "keratinocyte_prop", "HS1: deconvolved keratinocytes", "viridis")
    panel(ax, "D")
    ax = fig.add_subplot(gs[1, 1])
    spatial(ax, spots[spots.sample_id == "HS2"], "keratinocyte_prop", "HS2: deconvolved keratinocytes", "viridis")
    panel(ax, "E")
    ax = fig.add_subplot(gs[1, 2])
    cc = coloc[(coloc.score_name == "NIRG_core_score") & (coloc.group == "HS_lesional")]
    top = cc.groupby("celltype").spearman_r.apply(lambda x: x.abs().max()).sort_values(ascending=False).head(11).index
    hm = cc[cc.celltype.isin(top)].pivot_table(index="celltype", columns="sample_id", values="spearman_r", aggfunc="mean")
    heat(ax, hm, "NIRG-core co-localization by deconvolved cell type", "RdBu_r", 0)
    panel(ax, "F")
    return save(fig, "Figure9_finalHD_formal_spatial_deconvolution")


def contact_sheet(paths: dict[str, dict[str, str]]) -> Path:
    pngs = [Path(paths[f"Figure{i}"]["png"]) for i in range(1, 10)]
    tiles = []
    for p in pngs:
        im = Image.open(p).convert("RGB")
        im.thumbnail((720, 470))
        can = Image.new("RGB", (750, 525), "white")
        can.paste(im, ((750 - im.width) // 2, 42))
        ImageDraw.Draw(can).text((16, 12), p.stem, fill=(0, 0, 0))
        tiles.append(can)
    sheet = Image.new("RGB", (2250, 1645), "white")
    d = ImageDraw.Draw(sheet)
    d.text((22, 18), "Phase12B final high-density figures: fewer panels, no table-dominant main panels", fill=(0, 0, 0))
    for k, im in enumerate(tiles):
        r, c = divmod(k, 3)
        sheet.paste(im, (c * 750, 70 + r * 525))
    out = OUT / "contact_sheet" / "Phase12B_finalHD_contact_sheet.png"
    sheet.save(out, dpi=(180, 180))
    sheet.save(OUT / "contact_sheet" / "Phase12B_finalHD_contact_sheet.pdf", "PDF", resolution=180)
    return out


def reports(paths):
    migration = [
        ("Figure1", "cell-composition table and workflow boxes", "Supplementary Figure 1 / Methods schematic", "main figure now dominated by UMAP, score projection and dotplot"),
        ("Figure2", "dataset overview table and ML tier table", "Supplementary Table", "bulk main figure now dominated by volcano, directionality and evidence landscape"),
        ("Figure3", "threshold table and narrative claim boxes", "Supplementary Table", "main figure keeps ROC, metric matrix, probability distribution and permutation null"),
        ("Figure4", "ablation feature-set definitions table", "Supplementary Table", "main figure keeps ablation matrix and matched-control benchmark"),
        ("Figure5", "claim-boundary panel", "Discussion text / supplementary note", "main figure keeps pathway and TWAS evidence maps"),
        ("Figure6", "foundation-model readiness gate", "Supplementary note", "main figure adds frozen NIRG database/source support matrix"),
        ("Figure7", "top ligand-receptor table", "Supplementary Table", "main figure uses CellChat heatmap and LR network"),
        ("Figure8", "mechanism-evidence ladder", "Supplementary Figure", "main figure keeps virtual perturbation matrix, network and qPCR/WB priority"),
        ("Figure9", "input validation and spot QC tables", "Supplementary Figure/Table", "main figure keeps histology-backed spatial maps and colocalization matrix"),
    ]
    pd.DataFrame(migration, columns=["figure", "low_density_content_removed", "new_location", "reason"]).to_csv(TABLES / "supplement_migration_table.tsv", sep="\t", index=False)
    qc = []
    for fig, p in paths.items():
        qc.append({"figure": fig, "png": p["png"], "pdf": p["pdf"], "svg": p["svg"], "tiff": p["tiff"], "main_panel_count": {"Figure1": 5, "Figure2": 3, "Figure3": 4, "Figure4": 3, "Figure5": 3, "Figure6": 3, "Figure7": 3, "Figure8": 3, "Figure9": 6}[fig], "table_dominant_panel": "NO"})
    pd.DataFrame(qc).to_csv(TABLES / "phase12b_finalHD_figure_manifest.tsv", sep="\t", index=False)
    text = f"""# Phase12B Final High-Density Figure Polish Report

Generated: {datetime.now().isoformat(timespec='seconds')}

Status: Completed.

## Policy applied

- Main figures were reduced to 3-5 panels where possible, except Figure9 where six spatial panels are justified by spatial sample display.
- Table-dominant and claim-box panels were removed from main figures.
- Figure6 was strengthened with a frozen NIRG database/source-support matrix from the local NIRG gene-source table.
- No new biological analysis or new claim was added.
- TIFF, PDF, SVG and PNG were exported locally. OneDrive preview excludes TIFF to keep sync light.

## Remaining limitations

- These are computational figures; no qPCR/WB/IF validation was added.
- Figure7 and Figure8 network layout can still be manually refined if targeting a stricter visual style.
- Figure9 spatial sample size remains limited, even though the visualization is stronger.
"""
    (REPORTS / "phase12b_finalHD_report.md").write_text(text, encoding="utf-8")


def sync(paths):
    if DATA_ROOT.exists():
        if REMOTE_PHASE_DIR.exists():
            shutil.rmtree(REMOTE_PHASE_DIR)
        REMOTE_PHASE_DIR.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(PHASE_DIR, REMOTE_PHASE_DIR)
    one = Path.home() / "OneDrive"
    dest = one / f"HS_NIRG_Phase12B_finalHD_figures_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
    dest.mkdir(parents=True, exist_ok=True)
    for p in OUT.glob("*"):
        if p.is_file() and p.suffix.lower() != ".tiff":
            shutil.copy2(p, dest / p.name)
    shutil.copytree(OUT / "contact_sheet", dest / "contact_sheet", dirs_exist_ok=True)
    shutil.copytree(REPORTS, dest / "reports", dirs_exist_ok=True)
    shutil.copytree(TABLES, dest / "tables", dirs_exist_ok=True)
    (PHASE_DIR / "99_logs" / "phase12b_run_summary.txt").write_text(f"Completed: {datetime.now().isoformat(timespec='seconds')}\nOneDrive: {dest}\n", encoding="utf-8")
    return dest


def main():
    ensure_dirs()
    sns.set_theme(style="ticks", context="paper", font="Arial")
    arial_path = font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial",
        "font.sans-serif": ["Arial"],
        "font.size": 8,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "savefig.dpi": 260,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
    })
    (PHASE_DIR / "99_logs" / "phase12b_font_lock.txt").write_text(f"Arial font locked: {arial_path}\n", encoding="utf-8")
    funcs = [figure1, figure2, figure3, figure4, figure5, figure6, figure7, figure8, figure9]
    paths = {f"Figure{i}": fn() for i, fn in enumerate(funcs, 1)}
    contact_sheet(paths)
    reports(paths)
    sync(paths)


if __name__ == "__main__":
    main()
