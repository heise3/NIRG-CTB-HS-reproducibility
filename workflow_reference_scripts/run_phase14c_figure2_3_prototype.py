from __future__ import annotations

from datetime import datetime
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd


WORKSPACE = Path.cwd()
PROJECT = WORKSPACE / "HS_neurogenic_inflammation_multiomics_project"
IN14BR = PROJECT / "54_phase14b_r_specificity_repair"
OUT = PROJECT / "55_phase14c_CTB_Figure2_3_prototype"

DIRS = [
    "01_input_audit",
    "02_source_data",
    "03_figures/Figure2",
    "03_figures/Figure3",
    "04_panel_notes",
    "05_quality_audit",
    "06_reports",
    "99_logs",
]

PALETTE = {
    "HS": "#0072B2",
    "AD": "#D55E00",
    "PSO": "#009E73",
    "NIRG_core": "#0072B2",
    "NIRG_extended": "#CC79A7",
    "primary_disease_vs_healthy": "#4D4D4D",
    "sensitivity_lesion_vs_nonlesion": "#999999",
}


def ensure_dirs() -> None:
    for d in DIRS:
        (OUT / d).mkdir(parents=True, exist_ok=True)


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="ascii")


def save_all(fig: plt.Figure, base: Path) -> None:
    for ext in ["png", "pdf", "svg"]:
        kwargs = {"bbox_inches": "tight", "facecolor": "white"}
        if ext == "png":
            kwargs["dpi"] = 300
        fig.savefig(base.with_suffix(f".{ext}"), **kwargs)


def style_axes(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="both", labelsize=7)
    ax.title.set_fontsize(9)
    ax.xaxis.label.set_fontsize(8)
    ax.yaxis.label.set_fontsize(8)


def panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(
        -0.12,
        1.08,
        label,
        transform=ax.transAxes,
        fontsize=11,
        fontweight="bold",
        va="top",
        ha="left",
    )


def clean_name(value: str) -> str:
    if value == "inflammation_general_reference_size_matched":
        return "general inflammation"
    return (
        value.replace("inflammation_", "")
        .replace("_axis_fixed", "")
        .replace("_reference", "")
        .replace("_size_matched", "")
        .replace("keratinocyte_barrier", "barrier")
        .replace("random", "random")
        .replace("expression_matched", "expression")
        .replace("_", " ")
    )


def load_inputs() -> dict[str, pd.DataFrame]:
    required = {
        "dss_summary": IN14BR / "04_recomputed_DSS_ASS" / "DSS_results_repaired.tsv",
        "dss_dataset": IN14BR / "04_recomputed_DSS_ASS" / "DSS_dataset_effects_repaired.tsv",
        "ass_summary": IN14BR / "04_recomputed_DSS_ASS" / "ASS_control_family_summary_repaired.tsv",
        "ass_dataset": IN14BR / "04_recomputed_DSS_ASS" / "ASS_results_repaired.tsv",
        "fms": IN14BR / "05_failure_modes" / "FMS_repaired_flags.tsv",
        "control_manifest": IN14BR / "03_refined_controls" / "refined_inflammation_control_sets.tsv",
        "dataset_lock": IN14BR / "02_psoriasis_repair" / "repaired_dataset_lock.tsv",
    }
    audit_rows = []
    frames = {}
    for key, path in required.items():
        exists = path.exists()
        audit_rows.append(
            {
                "input_name": key,
                "path": str(path),
                "exists": exists,
                "size_bytes": path.stat().st_size if exists else "",
            }
        )
        if not exists:
            raise FileNotFoundError(path)
        frames[key] = read_tsv(path)
    write_tsv(pd.DataFrame(audit_rows), OUT / "01_input_audit" / "phase14c_input_audit.tsv")
    return frames


def build_source_data(frames: dict[str, pd.DataFrame]) -> dict[str, pd.DataFrame]:
    ass_summary = frames["ass_summary"].copy()
    ass_dataset = frames["ass_dataset"].copy()
    dss_summary = frames["dss_summary"].copy()
    dss_dataset = frames["dss_dataset"].copy()
    fms = frames["fms"].copy()
    control_manifest = frames["control_manifest"].copy()

    iterative = ass_summary[ass_summary["control_mode"].eq("iterative_size_matched")].copy()
    fixed = ass_summary[ass_summary["control_mode"].eq("fixed_biological_axis_not_size_matched")].copy()
    fixed_dataset = ass_dataset[
        ass_dataset["control_mode"].eq("fixed_biological_axis_not_size_matched")
    ].copy()

    disease_heat = dss_summary.melt(
        id_vars=["gene_set", "scope", "DSS_signed_HS_minus_max_AD_PSO", "decision"],
        value_vars=["HS_mean_z", "AD_mean_z", "PSO_mean_z"],
        var_name="disease_metric",
        value_name="mean_z",
    )
    disease_heat["disease"] = disease_heat["disease_metric"].str.replace("_mean_z", "", regex=False)

    fig2_source = pd.concat(
        [
            control_manifest.assign(panel="Figure2A_control_axis_design"),
            iterative.assign(panel="Figure2B_iterative_control_ASS"),
            fixed.assign(panel="Figure2C_fixed_axis_summary"),
            fixed_dataset.assign(panel="Figure2D_dataset_fixed_axis_delta"),
        ],
        ignore_index=True,
        sort=False,
    )
    fig3_source = pd.concat(
        [
            disease_heat.assign(panel="Figure3A_disease_mean_z_heatmap"),
            dss_dataset.assign(panel="Figure3B_dataset_effects"),
            dss_summary.assign(panel="Figure3C_DSS_summary"),
            fms.assign(panel="Figure3D_failure_mode_score"),
        ],
        ignore_index=True,
        sort=False,
    )

    write_tsv(fig2_source, OUT / "02_source_data" / "Figure2_CTB_ASS_failure_mode_source_data.tsv")
    write_tsv(fig3_source, OUT / "02_source_data" / "Figure3_CTB_DSS_transfer_failure_mode_source_data.tsv")
    write_tsv(iterative, OUT / "02_source_data" / "Figure2B_iterative_ASS_source_data.tsv")
    write_tsv(fixed, OUT / "02_source_data" / "Figure2C_fixed_axis_summary_source_data.tsv")
    write_tsv(fixed_dataset, OUT / "02_source_data" / "Figure2D_fixed_axis_dataset_source_data.tsv")
    write_tsv(disease_heat, OUT / "02_source_data" / "Figure3A_disease_heatmap_source_data.tsv")
    write_tsv(dss_dataset, OUT / "02_source_data" / "Figure3B_dataset_effect_source_data.tsv")
    write_tsv(dss_summary, OUT / "02_source_data" / "Figure3C_DSS_summary_source_data.tsv")
    write_tsv(fms, OUT / "02_source_data" / "Figure3D_FMS_source_data.tsv")

    return {
        "iterative": iterative,
        "fixed": fixed,
        "fixed_dataset": fixed_dataset,
        "disease_heat": disease_heat,
        "dss_dataset": dss_dataset,
        "dss_summary": dss_summary,
        "fms": fms,
        "control_manifest": control_manifest,
        "fig2_source": fig2_source,
        "fig3_source": fig3_source,
    }


def plot_figure2(src: dict[str, pd.DataFrame]) -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8,
            "axes.linewidth": 0.7,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    fig = plt.figure(figsize=(11.6, 7.4), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.15], height_ratios=[1, 1])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # A: axis design schematic from control manifest.
    panel_label(ax_a, "A")
    ax_a.set_axis_off()
    ax_a.set_title("NIRG axis benchmark design", loc="left", pad=8)
    lanes = [
        ("NIRG core", "frozen core set", PALETTE["NIRG_core"]),
        ("NIRG extended", "frozen extended set", PALETTE["NIRG_extended"]),
        ("Random", "size-matched null", "#7F7F7F"),
        ("Expression", "expression-matched null", "#BCBD22"),
        ("General inflammation", "size-matched inflammatory genes", "#E69F00"),
        ("Disease axes", "AD type-2 / PSO IL17 / HS neutrophil", "#D55E00"),
    ]
    y0 = 0.86
    for i, (name, desc, color) in enumerate(lanes):
        y = y0 - i * 0.13
        rect = patches.FancyBboxPatch(
            (0.02, y - 0.055),
            0.42,
            0.085,
            boxstyle="round,pad=0.012,rounding_size=0.012",
            facecolor=color,
            edgecolor="none",
            alpha=0.86,
            transform=ax_a.transAxes,
        )
        ax_a.add_patch(rect)
        ax_a.text(0.04, y - 0.012, name, color="white", fontweight="bold", transform=ax_a.transAxes, fontsize=7.6)
        ax_a.text(0.49, y - 0.012, desc, color="#333333", transform=ax_a.transAxes, fontsize=8)
    ax_a.annotate(
        "compare effect sizes\nwithin each dataset",
        xy=(0.72, 0.48),
        xytext=(0.50, 0.25),
        arrowprops=dict(arrowstyle="->", lw=0.8, color="#555555"),
        fontsize=8,
        color="#333333",
        xycoords=ax_a.transAxes,
        textcoords=ax_a.transAxes,
    )
    ax_a.text(
        0.02,
        0.02,
        "Prototype only: visualizes benchmark logic, not a biological conclusion.",
        transform=ax_a.transAxes,
        fontsize=7,
        color="#555555",
    )

    # B: median ASS_z for iterative controls.
    panel_label(ax_b, "B")
    iterative = src["iterative"].copy()
    iterative["x_label"] = iterative["control_family"].map(clean_name)
    order = ["random", "expression", "general inflammation"]
    iterative["ass_z"] = pd.to_numeric(iterative["median_ASS_z"], errors="coerce")
    b_pivot = iterative.pivot(index="gene_set", columns="x_label", values="ass_z").reindex(
        ["NIRG_core", "NIRG_extended"]
    )[order]
    norm = mcolors.TwoSlopeNorm(vmin=-18, vcenter=0, vmax=4)
    im_b = ax_b.imshow(b_pivot.values, cmap="RdBu_r", norm=norm, aspect="auto")
    ax_b.set_xticks(range(len(order)))
    ax_b.set_xticklabels(order, rotation=20, ha="right")
    ax_b.set_yticks(range(len(b_pivot.index)))
    ax_b.set_yticklabels([idx.replace("_", " ") for idx in b_pivot.index])
    for i in range(b_pivot.shape[0]):
        for j in range(b_pivot.shape[1]):
            val = b_pivot.values[i, j]
            ax_b.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=8, color="#111111")
    ax_b.set_title("Iterative negative-control benchmark", loc="left")
    cbar_b = fig.colorbar(im_b, ax=ax_b, fraction=0.046, pad=0.02)
    cbar_b.ax.tick_params(labelsize=7)
    cbar_b.set_label("Median ASS z-score", fontsize=8)
    style_axes(ax_b)
    ax_b.spines["top"].set_visible(True)
    ax_b.spines["right"].set_visible(True)

    # C: fixed biological axis heatmap.
    panel_label(ax_c, "C")
    fixed = src["fixed"].copy()
    fixed["axis"] = fixed["control_family"].map(clean_name)
    fixed["delta"] = pd.to_numeric(fixed["median_NIRG_minus_control_delta"], errors="coerce")
    pivot = fixed.pivot(index="axis", columns="gene_set", values="delta")
    pivot = pivot[["NIRG_core", "NIRG_extended"]]
    im = ax_c.imshow(pivot.values, cmap="RdBu_r", vmin=-2.2, vmax=2.2, aspect="auto")
    ax_c.set_yticks(np.arange(len(pivot.index)))
    ax_c.set_yticklabels(pivot.index)
    ax_c.set_xticks(np.arange(len(pivot.columns)))
    ax_c.set_xticklabels([c.replace("_", " ") for c in pivot.columns], rotation=20, ha="right")
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            val = pivot.values[i, j]
            ax_c.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=7, color="#111111")
    ax_c.set_title("NIRG minus fixed disease-axis effect", loc="left")
    cbar = fig.colorbar(im, ax=ax_c, fraction=0.046, pad=0.02)
    cbar.ax.tick_params(labelsize=7)
    cbar.set_label("Delta Cohen's d", fontsize=8)
    style_axes(ax_c)
    ax_c.spines["top"].set_visible(True)
    ax_c.spines["right"].set_visible(True)

    # D: dataset-level fixed-axis deltas.
    panel_label(ax_d, "D")
    fixed_dataset = src["fixed_dataset"].copy()
    fixed_dataset["axis"] = fixed_dataset["control_family"].map(clean_name)
    fixed_dataset["delta"] = pd.to_numeric(fixed_dataset["NIRG_minus_control_delta"], errors="coerce")
    axis_order = list(pivot.index)
    y_pos = {a: i for i, a in enumerate(axis_order)}
    markers = {"NIRG_core": "o", "NIRG_extended": "s"}
    rng_offsets = {"HS": -0.18, "AD": 0.0, "PSO": 0.18}
    for _, row in fixed_dataset.iterrows():
        ax_d.scatter(
            row["delta"],
            y_pos[row["axis"]] + rng_offsets.get(row["disease"], 0),
            s=32,
            marker=markers.get(row["gene_set"], "o"),
            color=PALETTE.get(row["disease"], "#333333"),
            edgecolor="white",
            linewidth=0.35,
            alpha=0.78,
        )
    ax_d.axvline(0, color="#333333", lw=0.8)
    ax_d.set_yticks(range(len(axis_order)))
    ax_d.set_yticklabels(axis_order)
    ax_d.set_xlabel("Dataset-level NIRG minus fixed-axis effect")
    ax_d.set_title("Failure mode: fixed inflammatory axes often dominate", loc="left")
    style_axes(ax_d)
    legend_handles = [
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["HS"], label="HS", markersize=6),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["AD"], label="AD", markersize=6),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["PSO"], label="PSO", markersize=6),
        plt.Line2D([0], [0], marker="s", color="#333333", label="extended", markersize=6, linestyle="none"),
        plt.Line2D([0], [0], marker="o", color="#333333", label="core", markersize=6, linestyle="none"),
    ]
    ax_d.legend(handles=legend_handles, frameon=False, fontsize=7, loc="upper center", ncol=5, bbox_to_anchor=(0.5, -0.16))

    fig.suptitle("Figure 2 prototype: NIRG axis ablation and negative-control benchmark", fontsize=12, y=1.02)
    save_all(fig, OUT / "03_figures" / "Figure2" / "Figure2_CTB_ASS_failure_mode_prototype")
    plt.close(fig)


def plot_figure3(src: dict[str, pd.DataFrame]) -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8,
            "axes.linewidth": 0.7,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    fig = plt.figure(figsize=(11.2, 7.4), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[0.95, 1.25], height_ratios=[1, 1])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # A: disease mean z heatmap.
    panel_label(ax_a, "A")
    heat = src["disease_heat"].copy()
    heat["row"] = heat["gene_set"].str.replace("_", " ") + " | " + heat["scope"]
    heat["mean_z"] = pd.to_numeric(heat["mean_z"], errors="coerce")
    row_order = [
        "NIRG core | primary_only",
        "NIRG core | primary_plus_sensitivity",
        "NIRG extended | primary_only",
        "NIRG extended | primary_plus_sensitivity",
    ]
    pivot = heat.pivot(index="row", columns="disease", values="mean_z").reindex(row_order)[["HS", "AD", "PSO"]]
    im = ax_a.imshow(pivot.values, cmap="RdBu_r", vmin=-1.6, vmax=1.6, aspect="auto")
    ax_a.set_yticks(np.arange(len(pivot.index)))
    ax_a.set_yticklabels(pivot.index)
    ax_a.set_xticks(np.arange(3))
    ax_a.set_xticklabels(["HS", "AD", "PSO"])
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            val = pivot.values[i, j]
            ax_a.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=7)
    ax_a.set_title("Disease-context mean NIRG effect", loc="left")
    cbar = fig.colorbar(im, ax=ax_a, fraction=0.046, pad=0.02)
    cbar.ax.tick_params(labelsize=7)
    cbar.set_label("Mean standardized effect", fontsize=8)
    style_axes(ax_a)
    ax_a.spines["top"].set_visible(True)
    ax_a.spines["right"].set_visible(True)

    # B: dataset-level NIRG effect sizes.
    panel_label(ax_b, "B")
    effects = src["dss_dataset"].copy()
    effects["effect"] = pd.to_numeric(effects["cohen_d_disease_vs_control"], errors="coerce")
    effects["dataset_label"] = effects["dataset_id"] + " (" + effects["disease"] + ")"
    order_df = effects[["dataset_id", "disease", "comparison_strength"]].drop_duplicates().copy()
    order_df["disease_order"] = order_df["disease"].map({"HS": 0, "AD": 1, "PSO": 2})
    order_df["strength_order"] = order_df["comparison_strength"].map(
        {"primary_disease_vs_healthy": 0, "sensitivity_lesion_vs_nonlesion": 1}
    )
    order_df = order_df.sort_values(["disease_order", "strength_order", "dataset_id"])
    dataset_order = list(order_df["dataset_id"])
    y_pos = {ds: i for i, ds in enumerate(dataset_order)}
    offsets = {"NIRG_core": -0.13, "NIRG_extended": 0.13}
    for _, row in effects.iterrows():
        marker = "o" if row["comparison_strength"] == "primary_disease_vs_healthy" else "^"
        ax_b.scatter(
            row["effect"],
            y_pos[row["dataset_id"]] + offsets[row["gene_set"]],
            s=46,
            marker=marker,
            color=PALETTE[row["gene_set"]],
            edgecolor="white",
            linewidth=0.45,
            alpha=0.92,
        )
    ax_b.axvline(0, color="#333333", lw=0.8)
    ax_b.set_yticks(range(len(dataset_order)))
    labels = [
        f"{ds} ({order_df.loc[order_df['dataset_id'].eq(ds), 'disease'].iloc[0]})"
        for ds in dataset_order
    ]
    ax_b.set_yticklabels(labels)
    ax_b.set_xlabel("Cohen's d: disease/lesion vs control")
    ax_b.set_title("Dataset-level transferability effects", loc="left")
    style_axes(ax_b)
    handles = [
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["NIRG_core"], label="NIRG core", markersize=6),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["NIRG_extended"], label="NIRG extended", markersize=6),
        plt.Line2D([0], [0], marker="o", color="#333333", label="primary", linestyle="none", markersize=6),
        plt.Line2D([0], [0], marker="^", color="#333333", label="sensitivity", linestyle="none", markersize=6),
    ]
    ax_b.legend(handles=handles, frameon=False, fontsize=7, loc="lower right", ncol=2)

    # C: DSS signed score summary.
    panel_label(ax_c, "C")
    dss = src["dss_summary"].copy()
    dss["DSS"] = pd.to_numeric(dss["DSS_signed_HS_minus_max_AD_PSO"], errors="coerce")
    dss["label"] = dss["gene_set"].str.replace("_", " ") + "\n" + dss["scope"].str.replace("_", " ")
    colors = [PALETTE[g] for g in dss["gene_set"]]
    ax_c.barh(np.arange(len(dss)), dss["DSS"], color=colors, alpha=0.82)
    ax_c.axvline(0, color="#333333", lw=0.8)
    ax_c.set_yticks(np.arange(len(dss)))
    ax_c.set_yticklabels(dss["label"])
    ax_c.set_xlabel("DSS: HS minus max(AD, PSO)")
    ax_c.set_title("No positive HS-specific DSS after repair", loc="left")
    ax_c.set_xlim(min(-1.35, dss["DSS"].min() - 0.1), 0.12)
    for i, val in enumerate(dss["DSS"]):
        ax_c.text(val + 0.05 if val < 0 else val + 0.03, i, f"{val:.2f}", va="center", ha="left", fontsize=7, color="white" if val < -0.35 else "#111111")
    style_axes(ax_c)

    # D: FMS dataset reliability strip.
    panel_label(ax_d, "D")
    fms = src["fms"].copy()
    fms["FMS_score"] = pd.to_numeric(fms["FMS_score"], errors="coerce")
    fms["sample_n"] = pd.to_numeric(fms["disease_n"], errors="coerce") + pd.to_numeric(fms["control_n"], errors="coerce")
    fms = fms.sort_values(["disease", "comparison_strength", "dataset_id"])
    x = np.arange(len(fms))
    bars = ax_d.bar(
        x,
        fms["FMS_score"],
        color=[PALETTE.get(d, "#333333") for d in fms["disease"]],
        alpha=0.82,
        edgecolor="white",
        linewidth=0.5,
    )
    ax_d.set_xticks(x)
    ax_d.set_xticklabels(fms["dataset_id"], rotation=45, ha="right")
    ax_d.set_ylabel("Failure mode score")
    ax_d.set_title("Dataset reliability constraints must stay visible", loc="left")
    for i, (_, row) in enumerate(fms.iterrows()):
        if row["comparison_strength"] == "sensitivity_lesion_vs_nonlesion":
            bars[i].set_hatch("//")
        if row["FMS_score"] > 0:
            ax_d.text(i, row["FMS_score"] + 0.12, str(int(row["FMS_score"])), ha="center", va="bottom", fontsize=7)
    ax_d.set_ylim(0, max(6.8, fms["FMS_score"].max() + 1.0))
    style_axes(ax_d)
    legend_handles = [
        patches.Patch(facecolor=PALETTE["HS"], label="HS"),
        patches.Patch(facecolor=PALETTE["AD"], label="AD"),
        patches.Patch(facecolor=PALETTE["PSO"], label="PSO"),
        patches.Patch(facecolor="#BBBBBB", hatch="//", label="sensitivity", edgecolor="#333333"),
    ]
    ax_d.legend(handles=legend_handles, frameon=False, fontsize=7, loc="upper left", ncol=4)

    fig.suptitle("Figure 3 prototype: disease-specificity transferability and failure modes", fontsize=12, y=1.02)
    save_all(fig, OUT / "03_figures" / "Figure3" / "Figure3_CTB_DSS_transfer_failure_mode_prototype")
    plt.close(fig)


def write_reports(src: dict[str, pd.DataFrame]) -> None:
    input_audit = f"""# Phase14C input audit

Generated: {datetime.now().isoformat(timespec='seconds')}

Input root:
{IN14BR}

All required Phase14B-R tables were found and parsed.

Rows:
- DSS summary: {len(src['dss_summary'])}
- DSS dataset effects: {len(src['dss_dataset'])}
- ASS summary: {len(src['iterative']) + len(src['fixed'])}
- ASS fixed-axis dataset rows: {len(src['fixed_dataset'])}
- FMS rows: {len(src['fms'])}

No new biological analysis was performed. Phase14C only reorganized Phase14B-R outputs into Figure2/Figure3 prototype source data and visual prototypes.
"""
    write_text(OUT / "01_input_audit" / "phase14c_input_audit.md", input_audit)

    figure2_note = """# Figure 2 panel design note

Figure 2 prototype title:
NIRG axis ablation and negative-control benchmark.

Panel A:
Benchmark design schematic. It shows frozen NIRG sets and comparator axes. Claim boundary: design logic only.

Panel B:
Median ASS z-score against iterative controls. It shows whether NIRG sets exceed random, expression-matched, and general inflammation controls. Claim boundary: axis-specificity benchmark only.

Panel C:
Median NIRG minus fixed biological disease-axis effect. Fixed axes are not size-matched nulls, so this panel is a biological comparator, not a formal statistical null.

Panel D:
Dataset-level NIRG minus fixed-axis effect. It exposes failure modes where inflammatory axes dominate NIRG signals. Claim boundary: benchmark/failure-mode evidence only.
"""
    write_text(OUT / "04_panel_notes" / "Figure2_panel_design_note.md", figure2_note)

    figure3_note = """# Figure 3 panel design note

Figure 3 prototype title:
Disease-specificity transferability and failure modes.

Panel A:
Disease-context mean NIRG effects across HS, AD and psoriasis. Claim boundary: disease-context benchmark only.

Panel B:
Dataset-level NIRG effect sizes. Shape indicates primary versus sensitivity comparison. Claim boundary: module-level effect only.

Panel C:
DSS score summary. Positive values would support HS-specific superiority; current repaired values are negative. Claim boundary: no HS-specific superiority established.

Panel D:
Failure Mode Score by dataset. It forces sample-mapping and comparison-strength limitations to remain visible. Claim boundary: reliability audit only.
"""
    write_text(OUT / "04_panel_notes" / "Figure3_panel_design_note.md", figure3_note)

    quality = """# Phase14C figure prototype quality audit

1. Each panel answers a benchmark question:
PASS. Figure2 tests axis specificity against controls; Figure3 tests disease-context transferability and reliability.

2. Source data availability:
PASS. Combined and panel-level source data files were generated under `02_source_data`.

3. Over-decoration:
PASS. Figures use white background, colorblind-safe colors, no 3D effects, no gradients, and minimal gridlines.

4. Information density:
PASS for prototype. Each figure contains four data-bearing or design-bearing panels. Tables were avoided in the figure body.

5. Claim boundary:
PASS. Panels explicitly encode failure modes and avoid biomarker or causal language.

6. Main issue:
The current results are not strong positive specificity evidence. Figure2/3 should therefore be framed as failure-mode-aware benchmark panels, not confirmatory NIRG-specific mechanism panels.

7. Need final redraw:
YES. These are prototype figures. Final manuscript figures should refine spacing, labels, and panel ordering after the Figure1-9 CTB system is fully locked.
"""
    write_text(OUT / "05_quality_audit" / "Figure2_3_prototype_quality_audit.md", quality)

    report = f"""[PHASE 14C COPYABLE REPORT]

1. Completion status:
Completed.

2. Objective:
Built prototype Figure2 and Figure3 for the NIRG-CTB framework using Phase14B-R DSS/ASS/FMS results. No new biological conclusion was added and no final submission-grade figure was claimed.

3. Output directory:
{OUT}

4. Main outputs:
- 03_figures/Figure2/Figure2_CTB_ASS_failure_mode_prototype.png/pdf/svg
- 03_figures/Figure3/Figure3_CTB_DSS_transfer_failure_mode_prototype.png/pdf/svg
- 02_source_data/Figure2_CTB_ASS_failure_mode_source_data.tsv
- 02_source_data/Figure3_CTB_DSS_transfer_failure_mode_source_data.tsv
- 04_panel_notes/Figure2_panel_design_note.md
- 04_panel_notes/Figure3_panel_design_note.md
- 05_quality_audit/Figure2_3_prototype_quality_audit.md

5. Figure2 message:
NIRG axis specificity is not robust against refined inflammation controls. NIRG_core does not exceed expression-matched/general inflammation controls in median ASS, and both NIRG_core and NIRG_extended are below fixed AD/PSO/HS inflammatory axes.

6. Figure3 message:
DSS remains negative after the specificity repair. The current benchmark does not support HS-specific superiority of the NIRG axis over AD/psoriasis contexts.

7. Why this helps the manuscript:
It turns a weak positive-claim problem into a transparent benchmark/failure-mode figure system. This is more defensible for a computational benchmark/resource manuscript than hiding negative controls.

8. Main limitation:
These are prototype figures, not final polished submission figures. They are suitable for deciding figure logic and panel density, not for manuscript submission as-is.

9. Recommended next phase:
Phase14D_CTB_CONTEXT_TRANSFER_SCORING. Re-map existing bulk, scRNA, spatial, virtual-perturbation and communication results into CTB transfer scores (CTS/STS/PCS/GASS/FMS), then decide whether Figures4-9 can be converted into the same benchmark grammar.

10. Claim boundary:
This phase supports figure-system prototyping only. It does not establish diagnostic biomarkers, causal mechanisms, true KO/OE, protein localization, drug efficacy, or an HS-specific NIRG mechanism.

Generated: {datetime.now().isoformat(timespec='seconds')}
"""
    write_text(OUT / "06_reports" / "phase14c_copyable_report.md", report)

    runtime = f"""# Phase14C runtime log

Generated: {datetime.now().isoformat(timespec='seconds')}

Input: {IN14BR}
Output: {OUT}

Actions:
- Parsed Phase14B-R DSS, ASS and FMS tables.
- Wrote combined and panel-level source data.
- Generated Figure2 and Figure3 prototypes in PNG/PDF/SVG.
- Wrote panel design notes and quality audit.

No new differential expression, ML, TWAS, scRNA, spatial, drug prediction, virtual KO/OE or final figure polishing was performed.
"""
    write_text(OUT / "99_logs" / "phase14c_runtime_log.md", runtime)


def main() -> None:
    ensure_dirs()
    frames = load_inputs()
    src = build_source_data(frames)
    plot_figure2(src)
    plot_figure3(src)
    write_reports(src)


if __name__ == "__main__":
    main()
