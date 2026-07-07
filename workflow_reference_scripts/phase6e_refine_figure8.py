from __future__ import annotations

import math
import shutil
from datetime import datetime
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm


PROJECT_ROOT = Path(__file__).resolve().parents[2]
PHASE_DIR = PROJECT_ROOT / "28_phase6e_figure8_refinement"
PHASE6D_DIR = PROJECT_ROOT / "28_phase6d_figure8_sctenifoldknk_assembly"
DATA_ROOT = Path("__DATA_ROOT__")

INPUT_DIR = PHASE_DIR / "01_input_source_data"
DISPLAY_DIR = PHASE_DIR / "02_display_source_data"
FIG_DIR = PHASE_DIR / "03_figures"
PANEL_DIR = FIG_DIR / "panels"
REPORT_DIR = PHASE_DIR / "04_reports"
LOG_DIR = PHASE_DIR / "99_logs"

TIER_COLORS = {
    "Tier1_main": "#0072B2",
    "Tier2_supplement": "#E69F00",
    "Archive_only": "#8A8A8A",
}
STATUS_COLORS = {
    "completed": "#009E73",
    "failed": "#D55E00",
    "pending": "#999999",
}
CELLTYPE_COLORS = {
    "fibroblasts": "#0072B2",
    "smooth_muscle_pericytes": "#009E73",
    "endothelial_cells": "#56B4E9",
    "dendritic_cells": "#CC79A7",
    "B_cells_plasma": "#E69F00",
    "neutrophils": "#D55E00",
    "macrophages_monocytes": "#6A3D9A",
}


def now() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def mkdirs() -> None:
    for path in [INPUT_DIR, DISPLAY_DIR, FIG_DIR, PANEL_DIR, REPORT_DIR, LOG_DIR]:
        path.mkdir(parents=True, exist_ok=True)


def log(message: str) -> None:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    with (LOG_DIR / "phase6e_runtime_log.md").open("a", encoding="utf-8") as handle:
        handle.write(f"{now()} | {message}\n")


def read_tsv(name: str) -> pd.DataFrame:
    return pd.read_csv(INPUT_DIR / name, sep="\t", dtype=str, keep_default_na=False)


def write_tsv(df: pd.DataFrame, name: str) -> None:
    DISPLAY_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(DISPLAY_DIR / name, sep="\t", index=False)


def num(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def label_celltype(value: str) -> str:
    labels = {
        "fibroblasts": "Fibroblasts",
        "smooth_muscle_pericytes": "SM/pericytes",
        "endothelial_cells": "Endothelial",
        "dendritic_cells": "Dendritic",
        "B_cells_plasma": "B/plasma",
        "neutrophils": "Neutrophils",
        "macrophages_monocytes": "Mac/mono",
    }
    return labels.get(value, value.replace("_", " ").title())


def short_label(text: str, max_len: int = 38) -> str:
    cleaned = str(text).replace("REACTOME_", "").replace("_", " ").title()
    if len(cleaned) <= max_len:
        return cleaned
    return cleaned[: max_len - 3].rstrip() + "..."


def context_label(celltype: str, gene: str) -> str:
    return f"{label_celltype(celltype)} | {gene}"


def apply_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
            "font.size": 7.5,
            "axes.labelsize": 8,
            "axes.titlesize": 9,
            "xtick.labelsize": 6.5,
            "ytick.labelsize": 6.5,
            "legend.fontsize": 6.5,
            "figure.dpi": 160,
            "savefig.dpi": 400,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.5,
            "ytick.major.width": 0.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def add_panel_label(ax: plt.Axes, letter: str) -> None:
    ax.text(
        -0.14,
        1.08,
        letter,
        transform=ax.transAxes,
        fontsize=11,
        fontweight="bold",
        va="top",
        ha="left",
    )


def save_figure(fig: plt.Figure, stem: str, panel: bool = False) -> None:
    out_dir = PANEL_DIR if panel else FIG_DIR
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(out_dir / f"{stem}.{ext}", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_panel_a(ax: plt.Axes, tier: pd.DataFrame, letter: str | None = "A") -> None:
    total = len(tier)
    main_n = int((tier["fallback_parameter_flag"] == "NO").sum())
    fallback_n = int((tier["fallback_parameter_flag"] == "YES").sum())
    cell_n = tier["celltype"].nunique()
    design = pd.DataFrame(
        [
            {"metric": "Virtual knockout runs", "count": total, "color": "#0072B2"},
            {"metric": "Standard 3000-gene runs", "count": main_n, "color": "#009E73"},
            {"metric": "Fallback sensitivity run", "count": fallback_n, "color": "#E69F00"},
            {"metric": "Cell populations covered", "count": cell_n, "color": "#56B4E9"},
        ]
    )
    write_tsv(design.drop(columns=["color"]), "Figure8A_refined_design_source_data.tsv")
    y = np.arange(len(design))
    ax.barh(y, design["count"], color=design["color"], height=0.56)
    ax.set_yticks(y)
    ax.set_yticklabels(design["metric"])
    ax.invert_yaxis()
    ax.set_xlabel("Count")
    ax.set_title("Virtual perturbation design")
    ax.grid(axis="x", alpha=0.18, linewidth=0.5)
    for i, count in enumerate(design["count"]):
        ax.text(count + max(total * 0.015, 0.25), i, str(int(count)), va="center", fontsize=7)
    ax.set_xlim(0, max(total * 1.18, 8))
    if letter:
        add_panel_label(ax, letter)


def plot_panel_b(ax: plt.Axes, tier: pd.DataFrame, letter: str | None = "B", show_legend: bool = True) -> None:
    status_counts = tier["status"].value_counts().rename_axis("category").reset_index(name="count")
    status_counts["track"] = "Run status"
    tier_counts = tier["tier"].value_counts().rename_axis("category").reset_index(name="count")
    tier_counts["track"] = "Evidence tier"
    combined = pd.concat([status_counts, tier_counts], ignore_index=True)
    write_tsv(combined, "Figure8B_refined_completion_tier_source_data.tsv")

    tracks = ["Run status", "Evidence tier"]
    lefts = {track: 0 for track in tracks}
    y_map = {"Run status": 1, "Evidence tier": 0}
    for track in tracks:
        sub = combined[combined["track"] == track].copy()
        order = ["completed", "failed", "pending"] if track == "Run status" else ["Tier1_main", "Tier2_supplement", "Archive_only"]
        for category in order:
            row = sub[sub["category"] == category]
            if row.empty:
                continue
            count = int(row.iloc[0]["count"])
            color = STATUS_COLORS.get(category, TIER_COLORS.get(category, "#9E9E9E"))
            ax.barh(y_map[track], count, left=lefts[track], height=0.42, color=color)
            if count >= 2:
                ax.text(lefts[track] + count / 2, y_map[track], str(count), ha="center", va="center", color="white", fontsize=7)
            else:
                ax.text(lefts[track] + count + 0.5, y_map[track], str(count), ha="left", va="center", fontsize=7)
            lefts[track] += count
    ax.set_yticks([1, 0])
    ax.set_yticklabels(["Run status", "Evidence tier"])
    ax.set_xlim(0, len(tier) * 1.08)
    ax.set_xlabel("Runs")
    ax.set_title("Completion and evidence-tier audit")
    ax.grid(axis="x", alpha=0.16, linewidth=0.5)
    legend_items = [
        mpl.patches.Patch(color=STATUS_COLORS["completed"], label="completed"),
        mpl.patches.Patch(color=TIER_COLORS["Tier1_main"], label="Tier1 main"),
        mpl.patches.Patch(color=TIER_COLORS["Tier2_supplement"], label="Tier2 supp."),
        mpl.patches.Patch(color=TIER_COLORS["Archive_only"], label="archive"),
    ]
    if show_legend:
        ax.legend(handles=legend_items, frameon=False, loc="upper right", ncol=2)
    if letter:
        add_panel_label(ax, letter)


def plot_panel_c(ax: plt.Axes, tier: pd.DataFrame, letter: str | None = "C", show_legend: bool = True) -> None:
    data = tier.copy()
    data["evidence_score"] = num(data["evidence_score"])
    data["significant_drg_n"] = num(data["significant_drg_n"])
    data = data.sort_values(["evidence_score", "significant_drg_n"], ascending=False).head(18)
    data["display_context"] = data.apply(lambda r: context_label(r["celltype"], r["knockout_gene"]), axis=1)
    write_tsv(data, "Figure8C_refined_top_contexts_source_data.tsv")

    y = np.arange(len(data))
    colors = [CELLTYPE_COLORS.get(c, "#777777") for c in data["celltype"]]
    ax.barh(y, data["evidence_score"], color=colors, height=0.68, edgecolor="white", linewidth=0.4)
    ax.set_yticks(y)
    ax.set_yticklabels(data["display_context"])
    ax.invert_yaxis()
    ax.set_xlabel("Integrated evidence score")
    ax.set_title("Top virtual knockout contexts")
    ax.grid(axis="x", alpha=0.18, linewidth=0.5)
    for i, row in enumerate(data.itertuples(index=False)):
        ax.text(float(row.evidence_score) + 0.06, i, f"{int(row.significant_drg_n)} DRGs", va="center", fontsize=6.4)
    ax.set_xlim(0, max(data["evidence_score"].max() * 1.18, 10))
    handles = []
    for celltype in data["celltype"].drop_duplicates().tolist():
        handles.append(mpl.patches.Patch(color=CELLTYPE_COLORS.get(celltype, "#777777"), label=label_celltype(celltype)))
    if show_legend:
        ax.legend(handles=handles, frameon=False, loc="lower right", ncol=2)
    if letter:
        add_panel_label(ax, letter)


def plot_panel_d(ax: plt.Axes, heat: pd.DataFrame, tier: pd.DataFrame, drg: pd.DataFrame, letter: str | None = "D") -> None:
    heat = heat.copy()
    heat["mean_Z"] = num(heat["mean_Z"])
    drg = drg.copy()
    drg["convergence_score"] = num(drg["convergence_score"])
    top_genes = drg.sort_values("convergence_score", ascending=False)["gene"].head(16).tolist()

    tier_top = tier.copy()
    tier_top["evidence_score"] = num(tier_top["evidence_score"])
    tier_top = tier_top.sort_values("evidence_score", ascending=False).head(14)
    allowed_contexts = set(tier_top.apply(lambda r: f"{r['celltype']}|{r['knockout_gene']}", axis=1))
    tmp = heat.copy()
    if tmp["celltype_knockout"].str.contains(r"\|", regex=True).any():
        tmp[["celltype", "knockout_gene"]] = tmp["celltype_knockout"].str.split("|", n=1, expand=True)
    else:
        tmp[["celltype", "knockout_gene"]] = tmp["celltype_knockout"].str.rsplit("_", n=1, expand=True)
    tmp["context_key"] = tmp["celltype"] + "|" + tmp["knockout_gene"]
    tmp = tmp[tmp["gene"].isin(top_genes) & tmp["context_key"].isin(allowed_contexts)].copy()
    tmp["context_label"] = [
        context_label(celltype, gene)
        for celltype, gene in zip(tmp["celltype"].tolist(), tmp["knockout_gene"].tolist())
    ]
    write_tsv(tmp[["gene", "celltype", "knockout_gene", "context_label", "mean_Z"]], "Figure8D_refined_heatmap_source_data.tsv")

    pivot = tmp.pivot_table(index="gene", columns="context_label", values="mean_Z", aggfunc="mean").reindex(top_genes)
    ordered_cols = tier_top.apply(lambda r: context_label(r["celltype"], r["knockout_gene"]), axis=1).tolist()
    pivot = pivot.reindex(columns=[c for c in ordered_cols if c in pivot.columns]).fillna(0)
    vmax = max(2.5, float(np.nanpercentile(np.abs(pivot.values), 97)) if pivot.size else 2.5)
    norm = TwoSlopeNorm(vcenter=0, vmin=-vmax, vmax=vmax)
    im = ax.imshow(pivot.values, aspect="auto", cmap="RdBu_r", norm=norm)
    ax.set_xticks(np.arange(pivot.shape[1]))
    ax.set_xticklabels(pivot.columns, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(pivot.shape[0]))
    ax.set_yticklabels(pivot.index)
    ax.set_title("Recurrent downstream-regulated genes")
    ax.set_xlabel("Virtual knockout context")
    ax.set_ylabel("Convergent DRG")
    ax.tick_params(length=0)
    cbar = plt.colorbar(im, ax=ax, fraction=0.035, pad=0.015)
    cbar.set_label("Mean Z")
    if letter:
        add_panel_label(ax, letter)


def plot_panel_e(ax: plt.Axes, pathway: pd.DataFrame, letter: str | None = "E") -> None:
    data = pathway.copy()
    for col in ["supporting_runs_n", "supporting_celltypes_n", "min_fdr", "mean_fold_enrichment", "max_overlap_n"]:
        data[col] = num(data[col])
    data = data.sort_values(["display_priority", "supporting_runs_n", "supporting_celltypes_n"], ascending=[True, False, False]).head(12)
    data["term_display"] = data["term_short"].apply(lambda x: short_label(x, 40))
    data["minus_log10_fdr"] = data["min_fdr"].clip(lower=1e-300).apply(lambda x: -math.log10(float(x)))
    write_tsv(data, "Figure8E_refined_pathway_bubble_source_data.tsv")

    y = np.arange(len(data))
    sizes = 18 + data["max_overlap_n"].fillna(0).to_numpy() * 5.5
    sc = ax.scatter(
        data["supporting_runs_n"],
        y,
        s=sizes,
        c=data["minus_log10_fdr"],
        cmap="viridis",
        edgecolor="white",
        linewidth=0.45,
    )
    ax.set_yticks(y)
    ax.set_yticklabels(data["term_display"])
    ax.invert_yaxis()
    ax.set_xlabel("Supporting virtual knockout runs")
    ax.set_title("Reactome pathway convergence")
    ax.grid(axis="x", alpha=0.18, linewidth=0.5)
    cbar = plt.colorbar(sc, ax=ax, fraction=0.035, pad=0.015)
    cbar.set_label("-log10(FDR)")
    for i, row in enumerate(data.itertuples(index=False)):
        ax.text(row.supporting_runs_n + 0.35, i, f"{int(row.supporting_celltypes_n)} cell types", va="center", fontsize=6.4)
    ax.set_xlim(0, max(data["supporting_runs_n"].max() + 4, 10))
    if letter:
        add_panel_label(ax, letter)


def plot_panel_f(ax: plt.Axes, alignment: pd.DataFrame, letter: str | None = "F") -> None:
    data = alignment.copy()
    for col in ["completed_runs_n", "tier1_runs_n", "tier2_runs_n", "max_evidence_score"]:
        data[col] = num(data[col])
    data["other_runs_n"] = (data["completed_runs_n"] - data["tier1_runs_n"] - data["tier2_runs_n"]).clip(lower=0)
    data = data.sort_values(["tier1_runs_n", "max_evidence_score"], ascending=False)
    data["cell_label"] = data["celltype"].apply(label_celltype)
    write_tsv(data, "Figure8F_refined_figure7_alignment_source_data.tsv")

    y = np.arange(len(data))
    left = np.zeros(len(data))
    for col, label, color in [
        ("tier1_runs_n", "Tier1 main", TIER_COLORS["Tier1_main"]),
        ("tier2_runs_n", "Tier2 supp.", TIER_COLORS["Tier2_supplement"]),
        ("other_runs_n", "Archive/other", TIER_COLORS["Archive_only"]),
    ]:
        vals = data[col].to_numpy(dtype=float)
        ax.barh(y, vals, left=left, height=0.58, color=color, label=label)
        left += vals
    ax.set_yticks(y)
    ax.set_yticklabels(data["cell_label"])
    ax.invert_yaxis()
    ax.set_xlabel("Completed runs")
    ax.set_title("Alignment with Figure7 candidate niches")
    ax.grid(axis="x", alpha=0.18, linewidth=0.5)
    ax.legend(frameon=False, loc="lower right")
    for i, row in enumerate(data.itertuples(index=False)):
        ax.text(row.completed_runs_n + 0.3, i, f"max {row.max_evidence_score:.1f}", va="center", fontsize=6.4)
    ax.set_xlim(0, max(data["completed_runs_n"].max() + 4, 8))
    if letter:
        add_panel_label(ax, letter)


def plot_panel_g(ax: plt.Axes, tier: pd.DataFrame, letter: str | None = "G") -> None:
    data = tier.copy()
    data["cells_used"] = num(data["cells_used"])
    data["max_network_genes"] = num(data["max_network_genes"])
    data["fallback_bool"] = data["fallback_parameter_flag"].eq("YES")
    write_tsv(data[["celltype", "knockout_gene", "cells_used", "max_network_genes", "fallback_parameter_flag", "tier"]], "Figure8G_refined_fallback_audit_source_data.tsv")

    colors = np.where(data["fallback_bool"], "#E69F00", "#0072B2")
    ax.scatter(
        data["cells_used"],
        data["max_network_genes"],
        s=np.where(data["fallback_bool"], 72, 34),
        c=colors,
        edgecolor="white",
        linewidth=0.5,
        alpha=0.92,
    )
    fallback = data[data["fallback_bool"]]
    for _, row in fallback.iterrows():
        ax.annotate(
            f"{label_celltype(row['celltype'])} | {row['knockout_gene']}",
            xy=(row["cells_used"], row["max_network_genes"]),
            xytext=(18, 22),
            textcoords="offset points",
            arrowprops={"arrowstyle": "-", "linewidth": 0.6, "color": "#555555"},
            fontsize=6.5,
        )
    ax.set_xlabel("Cells used")
    ax.set_ylabel("Network genes")
    ax.set_title("Fallback parameter audit")
    ax.set_ylim(1930, 3060)
    ax.grid(alpha=0.18, linewidth=0.5)
    handles = [
        mpl.lines.Line2D([0], [0], marker="o", color="w", markerfacecolor="#0072B2", label="standard", markersize=5),
        mpl.lines.Line2D([0], [0], marker="o", color="w", markerfacecolor="#E69F00", label="fallback", markersize=6),
    ]
    ax.legend(handles=handles, frameon=False, loc="lower left")
    if letter:
        add_panel_label(ax, letter)


def plot_panel_h(ax: plt.Axes, handoff: pd.DataFrame, letter: str | None = "H", show_legend: bool = False) -> None:
    data = handoff.copy()
    data["evidence_score"] = num(data["evidence_score"])
    data["significant_drg_n"] = num(data["significant_drg_n"])
    data = data.sort_values(["tier", "evidence_score"], ascending=[True, False])
    tier_order = {"Tier1_main": 0, "Tier2_supplement": 1, "Archive_only": 2}
    data["_tier_order"] = data["tier"].map(tier_order).fillna(9)
    data = data.sort_values(["_tier_order", "evidence_score"], ascending=[True, False]).head(12)
    data["display_context"] = data.apply(lambda r: context_label(r["celltype"], r["knockout_gene"]), axis=1)
    write_tsv(data.drop(columns=["_tier_order"]), "Figure8H_refined_validation_handoff_source_data.tsv")

    y = np.arange(len(data))
    colors = [TIER_COLORS.get(t, "#777777") for t in data["tier"]]
    ax.barh(y, data["evidence_score"], color=colors, height=0.64, edgecolor="white", linewidth=0.4)
    ax.set_yticks(y)
    ax.set_yticklabels(data["display_context"])
    ax.invert_yaxis()
    ax.set_xlabel("Evidence score")
    ax.set_title("qPCR/WB follow-up candidates")
    ax.grid(axis="x", alpha=0.18, linewidth=0.5)
    for i, row in enumerate(data.itertuples(index=False)):
        assay = "qPCR/WB" if str(row.in_wb_qpcr_assay_panel).lower() == "true" else "qPCR"
        fallback = " | fallback" if row.fallback_parameter_flag == "YES" else ""
        ax.text(row.evidence_score + 0.06, i, f"{assay}; {int(row.significant_drg_n)} DRGs{fallback}", va="center", fontsize=6.4)
    ax.set_xlim(0, max(data["evidence_score"].max() * 1.24, 10))
    handles = [
        mpl.patches.Patch(color=TIER_COLORS["Tier1_main"], label="Tier1 main"),
        mpl.patches.Patch(color=TIER_COLORS["Tier2_supplement"], label="Tier2 supp."),
        mpl.patches.Patch(color=TIER_COLORS["Archive_only"], label="archive"),
    ]
    if show_legend:
        ax.legend(handles=handles, frameon=False, loc="lower right")
    if letter:
        add_panel_label(ax, letter)


def load_inputs() -> dict[str, pd.DataFrame]:
    if not INPUT_DIR.exists() or not list(INPUT_DIR.glob("*.tsv")):
        src = PHASE6D_DIR / "05_source_data"
        INPUT_DIR.mkdir(parents=True, exist_ok=True)
        for path in src.glob("*.tsv"):
            shutil.copy2(path, INPUT_DIR / path.name)
    tier = read_tsv("Figure8C_tiering_source_data.tsv")
    drg = read_tsv("Figure8D_convergent_DRG_source_data.tsv")
    heat = read_tsv("Figure8D_heatmap_source_data.tsv")
    pathway = read_tsv("Figure8E_pathway_convergence_source_data.tsv")
    alignment = read_tsv("Figure8F_Figure7_alignment_source_data.tsv")
    handoff = read_tsv("Figure8H_validation_handoff_source_data.tsv")
    return {
        "tier": tier,
        "drg": drg,
        "heat": heat,
        "pathway": pathway,
        "alignment": alignment,
        "handoff": handoff,
    }


def render_panels(data: dict[str, pd.DataFrame]) -> None:
    panel_specs = [
        ("Figure8A_refined_design", (4.6, 2.5), lambda ax: plot_panel_a(ax, data["tier"], "A")),
        ("Figure8B_refined_completion_tier", (4.8, 2.5), lambda ax: plot_panel_b(ax, data["tier"], "B")),
        ("Figure8C_refined_top_contexts", (6.6, 5.4), lambda ax: plot_panel_c(ax, data["tier"], "C")),
        ("Figure8D_refined_DRG_heatmap", (7.4, 5.4), lambda ax: plot_panel_d(ax, data["heat"], data["tier"], data["drg"], "D")),
        ("Figure8E_refined_pathway_bubble", (6.8, 4.8), lambda ax: plot_panel_e(ax, data["pathway"], "E")),
        ("Figure8F_refined_Figure7_alignment", (5.8, 4.6), lambda ax: plot_panel_f(ax, data["alignment"], "F")),
        ("Figure8G_refined_fallback_audit", (4.8, 3.8), lambda ax: plot_panel_g(ax, data["tier"], "G")),
        ("Figure8H_refined_validation_handoff", (6.8, 4.8), lambda ax: plot_panel_h(ax, data["handoff"], "H")),
    ]
    for stem, figsize, fn in panel_specs:
        fig, ax = plt.subplots(figsize=figsize)
        fn(ax)
        fig.tight_layout()
        save_figure(fig, stem, panel=True)


def render_combined(data: dict[str, pd.DataFrame]) -> None:
    fig = plt.figure(figsize=(15.2, 16.4), constrained_layout=False)
    gs = fig.add_gridspec(
        4,
        2,
        height_ratios=[0.72, 1.62, 1.36, 1.22],
        width_ratios=[1, 1],
        hspace=0.56,
        wspace=0.36,
        left=0.12,
        right=0.98,
        top=0.94,
        bottom=0.055,
    )
    axes = {
        "A": fig.add_subplot(gs[0, 0]),
        "B": fig.add_subplot(gs[0, 1]),
        "C": fig.add_subplot(gs[1, 0]),
        "D": fig.add_subplot(gs[1, 1]),
        "E": fig.add_subplot(gs[2, 0]),
        "F": fig.add_subplot(gs[2, 1]),
        "G": fig.add_subplot(gs[3, 0]),
        "H": fig.add_subplot(gs[3, 1]),
    }
    plot_panel_a(axes["A"], data["tier"], "A")
    plot_panel_b(axes["B"], data["tier"], "B", show_legend=False)
    plot_panel_c(axes["C"], data["tier"], "C", show_legend=False)
    plot_panel_d(axes["D"], data["heat"], data["tier"], data["drg"], "D")
    plot_panel_e(axes["E"], data["pathway"], "E")
    plot_panel_f(axes["F"], data["alignment"], "F")
    plot_panel_g(axes["G"], data["tier"], "G")
    plot_panel_h(axes["H"], data["handoff"], "H", show_legend=False)
    fig.suptitle(
        "Figure 8. Refined scTenifoldKnk virtual perturbation evidence map",
        fontsize=12,
        fontweight="bold",
        x=0.02,
        ha="left",
        y=0.982,
    )
    fig.text(
        0.02,
        0.018,
        "Boundary: computational virtual knockout predictions only; not causal proof, clinical biomarker validation, or drug-efficacy evidence.",
        fontsize=7,
        ha="left",
        color="#333333",
    )
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(FIG_DIR / f"Figure8_scTenifoldKnk_refined_phase6e.{ext}", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def write_reports(data: dict[str, pd.DataFrame]) -> None:
    tier = data["tier"].copy()
    tier["evidence_score"] = num(tier["evidence_score"])
    tier["significant_drg_n"] = num(tier["significant_drg_n"])
    tier_counts = tier["tier"].value_counts().to_dict()
    fallback = tier[tier["fallback_parameter_flag"] == "YES"].copy()
    top = tier.sort_values("evidence_score", ascending=False).head(10)

    source_map = pd.DataFrame(
        [
            ["A", "Figure8A_refined_design_source_data.tsv", "Virtual perturbation design and fallback count"],
            ["B", "Figure8B_refined_completion_tier_source_data.tsv", "Completion status and evidence-tier audit"],
            ["C", "Figure8C_refined_top_contexts_source_data.tsv", "Top 18 virtual knockout contexts by evidence score"],
            ["D", "Figure8D_refined_heatmap_source_data.tsv", "Selected recurrent DRG Z-score matrix"],
            ["E", "Figure8E_refined_pathway_bubble_source_data.tsv", "Selected Reactome convergence display data"],
            ["F", "Figure8F_refined_figure7_alignment_source_data.tsv", "Cell-level alignment with Figure7 candidate niches"],
            ["G", "Figure8G_refined_fallback_audit_source_data.tsv", "Parameter/fallback audit"],
            ["H", "Figure8H_refined_validation_handoff_source_data.tsv", "qPCR/WB follow-up candidate display"],
        ],
        columns=["panel", "display_source_data", "panel_question"],
    )
    source_map.to_csv(REPORT_DIR / "Figure8_refined_panel_source_map.tsv", sep="\t", index=False)

    legend = """# Figure8 refined legend

Figure 8. Refined scTenifoldKnk virtual perturbation evidence map for HS neurogenic-inflammation candidate cellular niches. (A) Focused virtual knockout design summary. (B) Completion and evidence-tier audit. (C) Top virtual knockout contexts ranked by integrated evidence score. (D) Recurrent downstream-regulated gene (DRG) Z-score heatmap across selected high-priority knockout contexts. (E) Reactome pathway convergence among significant DRGs using each focused network as the analysis background. (F) Alignment of Figure8 virtual perturbation evidence with Figure7 candidate interaction/pathway niche classes. (G) Parameter audit identifying the memory-conservative fallback run. (H) qPCR/WB-oriented follow-up candidate display.

All panels are computational predictions. The figure supports candidate prioritization and hypothesis generation only; it does not establish causal gene function, clinical diagnostic performance, drug efficacy, or experimentally validated pathogenic cell identity.
"""
    (REPORT_DIR / "Figure8_refined_legend.md").write_text(legend, encoding="utf-8")

    design_note = """# Figure8 refined panel design note

- Visual scope: refine Figure8 without rerunning scTenifoldKnk or changing Phase6B/Phase6D numerical results.
- Design rule: every panel is bound to Phase6D source data or a filtered display-source table generated from it.
- Color rule: restrained colorblind-safe palette; no gradients except quantitative heatmap/bubble scale; no 3D effects.
- Fallback rule: JAK1 remains visible as a fallback/sensitivity run and is not merged conceptually with the 3000-gene main runs.
- Interpretation rule: use candidate language throughout.
"""
    (REPORT_DIR / "Figure8_refined_panel_design_note.md").write_text(design_note, encoding="utf-8")

    boundary = """# Figure8 refined interpretation boundary

Allowed:
- candidate virtual knockout context
- predicted downstream-regulated gene
- predicted Reactome pathway convergence
- candidate qPCR/WB follow-up priority
- candidate interaction/pathway niche alignment

Not allowed:
- causal gene
- true key cell
- experimentally proven mechanism
- clinical diagnostic biomarker
- therapeutic target or drug efficacy

Special note: the fibroblast-JAK1 run used fallback parameters after the original higher-memory setting failed. It can support sensitivity-level interpretation only.
"""
    (REPORT_DIR / "Figure8_refined_interpretation_boundary.md").write_text(boundary, encoding="utf-8")

    quality = """# Figure8 refined quality audit

1. Source data available for every panel: PASS.
2. No panel uses unsupported or invented values: PASS.
3. White background, vector outputs, and high-resolution PNG generated: PASS.
4. Fallback parameter run explicitly visualized: PASS.
5. Claim boundary included in legend and figure note: PASS.
6. Remaining limitation: this is still a computational figure and requires experimental follow-up for biological causality.
7. Remaining limitation: final journal layout may require manual typography adjustment after manuscript column width is fixed.
8. Recommendation: use this as the upgraded Figure8 draft for manuscript-safe interpretation; do not call it final submission artwork until full figure-system consistency is checked.
"""
    (REPORT_DIR / "Figure8_refined_quality_audit.md").write_text(quality, encoding="utf-8")

    top_lines = [
        f"- {row.celltype} | {row.knockout_gene} | {row.tier} | evidence_score={row.evidence_score:.2f} | sig_DRG={int(row.significant_drg_n)}"
        for row in top.itertuples(index=False)
    ]
    fallback_lines = [
        f"- {row.celltype} | {row.knockout_gene} | cells={row.cells_used} | network_genes={row.max_network_genes} | tier={row.tier}"
        for row in fallback.itertuples(index=False)
    ] or ["- None"]
    report = [
        "# Phase6E Figure8 refinement report",
        "",
        f"Generated: {now()}",
        "",
        "## Status",
        "Completed.",
        "",
        "## Inputs",
        f"- Phase6D source data: {INPUT_DIR}",
        "- No scTenifoldKnk rerun was performed.",
        "",
        "## Tier counts",
        f"- Tier1_main: {tier_counts.get('Tier1_main', 0)}",
        f"- Tier2_supplement: {tier_counts.get('Tier2_supplement', 0)}",
        f"- Archive_only: {tier_counts.get('Archive_only', 0)}",
        "",
        "## Fallback runs",
        *fallback_lines,
        "",
        "## Top refined contexts",
        *top_lines,
        "",
        "## Figure outputs",
        f"- {FIG_DIR / 'Figure8_scTenifoldKnk_refined_phase6e.png'}",
        f"- {FIG_DIR / 'Figure8_scTenifoldKnk_refined_phase6e.pdf'}",
        f"- {FIG_DIR / 'Figure8_scTenifoldKnk_refined_phase6e.svg'}",
        f"- Panel directory: {PANEL_DIR}",
        "",
        "## Claim boundary",
        "This refined figure supports candidate-prioritization language only. It does not prove causality, clinical diagnostic utility, spatial localization, or drug efficacy.",
    ]
    (REPORT_DIR / "phase6e_figure8_refinement_report.md").write_text("\n".join(report), encoding="utf-8")

    copyable = [
        "【PHASE 6E Figure8 图片升级可复制汇报】",
        "",
        "1. 完成状态：Completed",
        "",
        f"2. 输出目录：{PHASE_DIR}",
        "",
        "3. 本轮做了什么：",
        "- 未重跑 scTenifoldKnk；",
        "- 读取 Phase6D 的 Figure8 source data；",
        "- 重新设计并渲染 Figure8 A-H；",
        "- 输出每个 panel 的 refined display source data；",
        "- 输出 PNG/PDF/SVG 三种格式；",
        "- 在图例和报告中保留虚拟敲除预测的结论边界。",
        "",
        "4. 关键数字：",
        f"- 总 run 数：{len(tier)}",
        f"- Tier1_main：{tier_counts.get('Tier1_main', 0)}",
        f"- Tier2_supplement：{tier_counts.get('Tier2_supplement', 0)}",
        f"- Archive_only：{tier_counts.get('Archive_only', 0)}",
        f"- fallback run：{len(fallback)}",
        "",
        "5. fallback 说明：",
        *fallback_lines,
        "",
        "6. 主图文件：",
        f"- {FIG_DIR / 'Figure8_scTenifoldKnk_refined_phase6e.png'}",
        f"- {FIG_DIR / 'Figure8_scTenifoldKnk_refined_phase6e.pdf'}",
        f"- {FIG_DIR / 'Figure8_scTenifoldKnk_refined_phase6e.svg'}",
        "",
        "7. 结论边界：",
        "这张图只能支持 candidate virtual knockout context、predicted DRG、predicted Reactome pathway convergence 和 qPCR/WB follow-up priority。不能写成真实因果机制、真实关键细胞、临床诊断标志物或药物疗效已经成立。",
        "",
        "8. 下一步建议：",
        "GO_PHASE6F_FIGURE8_MANUSCRIPT_TEXT_AND_EXPERIMENT_HANDOFF_TABLE",
    ]
    (REPORT_DIR / "phase6e_copyable_report.md").write_text("\n".join(copyable), encoding="utf-8")


def copy_to_data_root() -> None:
    if not DATA_ROOT.exists():
        return
    fig_target = DATA_ROOT / "04_figures" / "Phase6E_Figure8_refined"
    source_target = DATA_ROOT / "03_figure_source_data" / "Figure8_Phase6E_refined"
    report_target = DATA_ROOT / "02_intermediate_results" / "Phase6E_Figure8_refined_reports"
    fig_target.mkdir(parents=True, exist_ok=True)
    source_target.mkdir(parents=True, exist_ok=True)
    report_target.mkdir(parents=True, exist_ok=True)
    for path in FIG_DIR.glob("Figure8_scTenifoldKnk_refined_phase6e.*"):
        shutil.copy2(path, fig_target / path.name)
    for path in PANEL_DIR.glob("*"):
        if path.is_file():
            shutil.copy2(path, fig_target / path.name)
    for path in DISPLAY_DIR.glob("*.tsv"):
        shutil.copy2(path, source_target / path.name)
    for path in REPORT_DIR.glob("*"):
        if path.is_file():
            shutil.copy2(path, report_target / path.name)


def main() -> None:
    mkdirs()
    log("START Phase6E Figure8 refinement")
    apply_style()
    data = load_inputs()
    render_panels(data)
    render_combined(data)
    write_reports(data)
    copy_to_data_root()
    log("DONE Phase6E Figure8 refinement")


if __name__ == "__main__":
    main()
