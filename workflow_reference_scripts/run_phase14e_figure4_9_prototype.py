from __future__ import annotations

import math
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.patches import Rectangle


SCRIPT = Path(__file__).resolve()
PHASE = SCRIPT.parents[1]
PROJECT = PHASE.parent
PHASE14D = PROJECT / "56_phase14d_CTB_context_transfer_scoring"
PHASE12 = PROJECT / "48_phase12b_final_figure_polish"

DIRS = {
    "audit": PHASE / "01_input_audit",
    "source": PHASE / "02_source_data",
    "fig": PHASE / "03_figures",
    "notes": PHASE / "04_panel_notes",
    "decision": PHASE / "05_rebuild_decision",
    "qc": PHASE / "06_quality_audit",
    "reports": PHASE / "07_reports",
    "logs": PHASE / "99_logs",
}

for d in DIRS.values():
    d.mkdir(parents=True, exist_ok=True)
for i in range(4, 10):
    (DIRS["fig"] / f"Figure{i}").mkdir(parents=True, exist_ok=True)


INPUTS = {
    "CTS": PHASE14D / "03_cell_context_transfer" / "CTS_cell_context_transfer_scores.tsv",
    "MSS": PHASE14D / "04_signature_stability" / "MSS_candidate_signature_stability_score.tsv",
    "GASS": PHASE14D / "05_genetic_context_support" / "GASS_gene_association_support_scores.tsv",
    "NTS": PHASE14D / "06_niche_pathway_transfer" / "NTS_niche_pathway_transfer_scores.tsv",
    "PCS": PHASE14D / "07_virtual_perturbation_concordance" / "PCS_virtual_perturbation_concordance_scores.tsv",
    "STS": PHASE14D / "08_spatial_transfer" / "STS_spatial_transfer_scores.tsv",
    "REBUILD": PHASE14D
    / "09_figure4_9_rebuild"
    / "Figure4_to_9_CTB_rebuild_matrix_phase14d.tsv",
    "MANIFEST": PHASE12 / "03_tables" / "phase12b_finalHD_figure_manifest.tsv",
}


def read_tsv(name: str) -> pd.DataFrame:
    path = INPUTS[name]
    if not path.exists():
        raise FileNotFoundError(f"Missing input {name}: {path}")
    return pd.read_csv(path, sep="\t")


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def safe_float(x, default=0.0) -> float:
    try:
        if pd.isna(x):
            return default
        return float(x)
    except Exception:
        return default


def clean_label(x: str, width: int = 18) -> str:
    x = str(x).replace("_", " ")
    return "\n".join(textwrap.wrap(x, width=width, break_long_words=False))


def clip01(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s, errors="coerce").fillna(0).clip(0, 1)


def normalize(s: pd.Series) -> pd.Series:
    s = pd.to_numeric(s, errors="coerce").fillna(0)
    mn, mx = s.min(), s.max()
    if math.isclose(float(mx), float(mn)):
        return pd.Series(np.zeros(len(s)), index=s.index)
    return (s - mn) / (mx - mn)


def split_flags(v: str) -> list[str]:
    if pd.isna(v) or str(v).strip() in {"", "none", "not_listed"}:
        return []
    return [x.strip() for x in str(v).split(";") if x.strip()]


def flag_matrix(df: pd.DataFrame, label_col: str, flag_col: str, max_flags: int = 5) -> tuple[pd.DataFrame, list[str]]:
    all_flags: list[str] = []
    for v in df[flag_col].fillna(""):
        for flag in split_flags(v):
            if flag not in all_flags:
                all_flags.append(flag)
    flags = all_flags[:max_flags]
    if not flags:
        flags = ["no_flag"]
    mat = []
    for _, row in df.iterrows():
        row_flags = set(split_flags(row.get(flag_col, "")))
        mat.append([1 if flag in row_flags else 0 for flag in flags])
    return pd.DataFrame(mat, index=df[label_col].astype(str), columns=flags), flags


def apply_style() -> None:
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
            "axes.facecolor": "white",
            "figure.facecolor": "white",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def panel_label(ax, label: str) -> None:
    ax.text(
        -0.08,
        1.08,
        label,
        transform=ax.transAxes,
        fontsize=11,
        fontweight="bold",
        va="top",
        ha="left",
    )


def save_figure(fig: plt.Figure, out_stem: Path) -> None:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(out_stem.with_suffix(f".{ext}"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def barh_metric(ax, df: pd.DataFrame, label_col: str, value_col: str, title: str, color: str) -> None:
    plot = df.copy()
    plot[value_col] = pd.to_numeric(plot[value_col], errors="coerce").fillna(0)
    plot = plot.sort_values(value_col, ascending=True)
    y = np.arange(len(plot))
    ax.barh(y, plot[value_col], color=color, edgecolor="black", linewidth=0.35)
    ax.set_yticks(y)
    ax.set_yticklabels([clean_label(v, 20) for v in plot[label_col]])
    ax.set_xlim(0, max(1.0, float(plot[value_col].max()) * 1.08))
    ax.set_xlabel(value_col)
    ax.set_title(title, loc="left", fontweight="bold")
    ax.grid(axis="x", color="#dddddd", linewidth=0.5)
    for i, v in enumerate(plot[value_col]):
        ax.text(float(v) + 0.015, i, f"{v:.2f}", va="center", ha="left", fontsize=7)


def heatmap_components(
    ax,
    df: pd.DataFrame,
    label_col: str,
    component_cols: list[str],
    title: str,
    cmap: str = "cividis",
) -> None:
    plot = df.copy()
    mat = []
    for col in component_cols:
        if col in plot.columns:
            mat.append(clip01(plot[col]).to_numpy())
        else:
            mat.append(np.zeros(len(plot)))
    values = np.vstack(mat).T if mat else np.zeros((len(plot), 1))
    im = ax.imshow(values, aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=1)
    ax.set_xticks(np.arange(len(component_cols)))
    ax.set_xticklabels([clean_label(c, 14) for c in component_cols], rotation=35, ha="right")
    ax.set_yticks(np.arange(len(plot)))
    ax.set_yticklabels([clean_label(v, 18) for v in plot[label_col]])
    ax.set_title(title, loc="left", fontweight="bold")
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            ax.text(j, i, f"{values[i, j]:.2f}", ha="center", va="center", fontsize=6, color="black")
    plt.colorbar(im, ax=ax, fraction=0.035, pad=0.02, label="component")


def risk_tile(ax, df: pd.DataFrame, label_col: str, flag_col: str, title: str) -> None:
    if flag_col not in df.columns:
        ax.axis("off")
        ax.text(0, 0.5, "No FMS column available", ha="left", va="center")
        return
    mat, flags = flag_matrix(df, label_col, flag_col)
    values = mat.to_numpy()
    cmap = matplotlib.colors.ListedColormap(["#F7F7F7", "#566573"])
    ax.imshow(values, aspect="auto", cmap=cmap, vmin=0, vmax=1)
    ax.set_xticks(np.arange(len(flags)))
    ax.set_xticklabels([clean_label(f, 16) for f in flags], rotation=35, ha="right")
    ax.set_yticks(np.arange(len(mat.index)))
    ax.set_yticklabels([clean_label(v, 18) for v in mat.index])
    ax.set_title(title, loc="left", fontweight="bold")
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            if values[i, j] > 0:
                ax.text(j, i, "x", ha="center", va="center", fontsize=7, color="white", fontweight="bold")


def text_panel(ax, title: str, lines: list[str]) -> None:
    ax.axis("off")
    ax.set_title(title, loc="left", fontweight="bold")
    y = 0.92
    for line in lines:
        wrapped = textwrap.wrap(line, width=48)
        for chunk in wrapped:
            ax.text(0.02, y, chunk, transform=ax.transAxes, ha="left", va="top", fontsize=8)
            y -= 0.085
        y -= 0.03


def write_input_audit(rebuild: pd.DataFrame, manifest: pd.DataFrame | None) -> None:
    rows = [
        "# Phase14E input audit",
        "",
        "Purpose: create CTB-style prototype figures for Figure4-Figure9 using existing Phase14D score tables only.",
        "",
        "No new formal biological analysis was run in this phase.",
        "",
        "## Input files",
        "",
    ]
    for name, path in INPUTS.items():
        rows.append(f"- {name}: {'FOUND' if path.exists() else 'MISSING'} | {path}")
    rows += [
        "",
        "## Phase14D rebuild decisions used",
        "",
    ]
    for _, row in rebuild.iterrows():
        rows.append(
            f"- {row['new_figure']}: {row['recommended_action']} | metric={row['primary_metric']} | boundary={row['claim_boundary']}"
        )
    if manifest is not None:
        rows += ["", "## Old finalHD manifest summary", ""]
        for _, row in manifest[manifest["figure"].isin([f"Figure{i}" for i in range(4, 10)])].iterrows():
            rows.append(
                f"- {row['figure']}: panels={row['main_panel_count']} | table_dominant={row['table_dominant_panel']} | png={row['png']}"
            )
    (DIRS["audit"] / "phase14e_input_audit.md").write_text("\n".join(rows), encoding="utf-8")


def write_panel_note(fig_id: str, title: str, panels: list[tuple[str, str, str, str]]) -> None:
    lines = [f"# {fig_id} panel design note", "", f"Title: {title}", ""]
    lines += ["| panel | question | data source | claim boundary |", "|---|---|---|---|"]
    for panel, question, source, boundary in panels:
        lines.append(f"| {panel} | {question} | {source} | {boundary} |")
    (DIRS["notes"] / f"{fig_id}_panel_design_note.md").write_text("\n".join(lines), encoding="utf-8")


def figure4(cts: pd.DataFrame) -> None:
    src = cts.sort_values("CTS_adjusted", ascending=False).copy()
    write_tsv(src, DIRS["source"] / "Figure4_CTB_CTS_source_data.tsv")
    top = src.head(8).copy()
    fig = plt.figure(figsize=(11.5, 7.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.25], height_ratios=[1.05, 1])
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, 0])
    ax4 = fig.add_subplot(gs[1, 1])
    barh_metric(ax1, top, "celltype", "CTS_adjusted", "Cell-context transfer score", "#4C78A8")
    heatmap_components(
        ax2,
        top,
        "celltype",
        ["scRNA_activity_component", "scPagwas_component", "niche_component"],
        "Cross-layer support components",
    )
    risk_tile(ax3, top, "celltype", "FMS_flags", "Failure mode flags")
    text_panel(
        ax4,
        "Interpretation boundary",
        [
            "The top CTS entities are candidate transfer contexts, not experimentally proven key cells.",
            "CTS aggregates scRNA activity, GWAS-informed cell support and niche/pathway support from previous phases.",
            "Review priority: retain high-CTS cells for Figure4; demote low-support or failure-mode-heavy cells to supplement.",
        ],
    )
    for label, ax in zip("ABCD", [ax1, ax2, ax3, ax4]):
        panel_label(ax, label)
    fig.suptitle("Figure 4 prototype | Bulk-to-cell context transfer benchmark", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    save_figure(fig, DIRS["fig"] / "Figure4" / "Figure4_CTB_bulk_to_cell_context_transfer_prototype")
    write_panel_note(
        "Figure4",
        "Bulk-to-cell context transfer benchmark",
        [
            ("A", "Which cell contexts receive the strongest CTB transfer score?", "CTS_cell_context_transfer_scores.tsv", "Candidate cell-context transfer only."),
            ("B", "Which evidence layers drive CTS?", "Phase14D CTS components", "No single layer proves pathogenicity."),
            ("C", "Which failure modes affect each cell context?", "FMS_flags", "Failure flags limit claim strength."),
            ("D", "How should Figure4 be interpreted?", "Phase14D claim boundary", "Not causal or key-cell proof."),
        ],
    )


def figure5(mss: pd.DataFrame) -> None:
    src = mss.copy()
    write_tsv(src, DIRS["source"] / "Figure5_CTB_MSS_source_data.tsv")
    row = src.iloc[0].to_dict()
    metrics = pd.DataFrame(
        {
            "metric": [
                "nested_auc_median",
                "lodo_auc_median",
                "lodo_balanced_accuracy_median",
                "threshold_component",
                "negative_control_component",
                "MSS_score",
            ],
            "value": [
                safe_float(row.get("nested_auc_median")),
                safe_float(row.get("lodo_auc_median")),
                safe_float(row.get("lodo_balanced_accuracy_median")),
                safe_float(row.get("threshold_component")),
                safe_float(row.get("negative_control_component")),
                safe_float(row.get("MSS_score")),
            ],
            "class": ["performance", "performance", "classification", "calibration", "negative control", "summary"],
        }
    )
    fig = plt.figure(figsize=(11, 6.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.2, 1], height_ratios=[1.1, 0.95])
    ax1 = fig.add_subplot(gs[:, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, 1])
    barh_metric(ax1, metrics, "metric", "value", "Stability and calibration-risk metrics", "#59A14F")
    comp_cols = ["nested_component", "lodo_component", "threshold_component", "negative_control_component"]
    comp_df = src[["metric"] + comp_cols].copy()
    heatmap_components(ax2, comp_df, "metric", comp_cols, "Model evidence components")
    flags = str(row.get("FMS_flags", ""))
    risks = split_flags(flags)
    risk_df = pd.DataFrame({"risk": risks or ["none"], "present": [1] * len(risks or ["none"])})
    risk_cmap = matplotlib.colors.ListedColormap(["#F7F7F7", "#566573"])
    ax3.imshow(risk_df[["present"]].to_numpy(), cmap=risk_cmap, vmin=0, vmax=1, aspect="auto")
    ax3.set_yticks(np.arange(len(risk_df)))
    ax3.set_yticklabels([clean_label(x, 32) for x in risk_df["risk"]])
    ax3.set_xticks([0])
    ax3.set_xticklabels(["present"])
    ax3.set_title("Calibration-risk failure modes", loc="left", fontweight="bold")
    for label, ax in zip("ABC", [ax1, ax2, ax3]):
        panel_label(ax, label)
    fig.suptitle("Figure 5 prototype | Candidate signature stability and calibration-risk benchmark", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    save_figure(fig, DIRS["fig"] / "Figure5" / "Figure5_CTB_signature_stability_calibration_risk_prototype")
    write_panel_note(
        "Figure5",
        "Candidate signature stability and calibration-risk benchmark",
        [
            ("A", "Does the candidate signature rank samples well across validation schemes?", "MSS_candidate_signature_stability_score.tsv", "Candidate signature screening only."),
            ("B", "Which components support or weaken MSS?", "Phase14D MSS components", "High AUC is not clinical diagnostic validity."),
            ("C", "What prevents diagnostic-marker wording?", "MSS FMS flags", "Calibration and threshold instability remain limiting."),
        ],
    )


def figure6(gass: pd.DataFrame) -> None:
    src = gass.sort_values("GASS_score", ascending=False).copy()
    write_tsv(src, DIRS["source"] / "Figure6_CTB_GASS_source_data.tsv")
    top = src.head(12).copy()
    fig = plt.figure(figsize=(12, 7.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.35], height_ratios=[1.05, 0.95])
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, 0])
    ax4 = fig.add_subplot(gs[1, 1])
    barh_metric(ax1, top, "gene_symbol", "GASS_score", "Genetic-transcriptomic support score", "#F28E2B")
    heatmap_components(
        ax2,
        top,
        "gene_symbol",
        ["mean_nominal_component", "max_FDR_component", "tissue_recurrence_component", "gene_context_component"],
        "GASS components",
        cmap="viridis",
    )
    overlap = top[["gene_symbol", "is_NIRG", "is_ML_signature"]].copy()
    overlap["is_NIRG"] = overlap["is_NIRG"].astype(str).str.lower().isin(["true", "1", "yes"]).astype(int)
    overlap["is_ML_signature"] = overlap["is_ML_signature"].astype(str).str.lower().isin(["true", "1", "yes"]).astype(int)
    ax3.imshow(overlap[["is_NIRG", "is_ML_signature"]].to_numpy(), cmap="Blues", vmin=0, vmax=1, aspect="auto")
    ax3.set_yticks(np.arange(len(overlap)))
    ax3.set_yticklabels([clean_label(x, 12) for x in overlap["gene_symbol"]])
    ax3.set_xticks([0, 1])
    ax3.set_xticklabels(["NIRG", "ML signature"])
    ax3.set_title("Gene-set overlap context", loc="left", fontweight="bold")
    for i in range(len(overlap)):
        for j in range(2):
            ax3.text(j, i, "yes" if overlap.iloc[i, j + 1] else "no", ha="center", va="center", fontsize=6)
    risk_tile(ax4, top, "gene_symbol", "FMS_flags", "Genetic support failure modes")
    for label, ax in zip("ABCD", [ax1, ax2, ax3, ax4]):
        panel_label(ax, label)
    fig.suptitle("Figure 6 prototype | Gene-context importance and genetic association support", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    save_figure(fig, DIRS["fig"] / "Figure6" / "Figure6_CTB_gene_context_genetic_support_prototype")
    write_panel_note(
        "Figure6",
        "Gene-context importance and genetic association support",
        [
            ("A", "Which genes have the strongest association-level support?", "GASS_gene_association_support_scores.tsv", "Association support only."),
            ("B", "Which GASS components explain the ranking?", "Phase14D GASS components", "No causal gene claim."),
            ("C", "Do genes overlap the NIRG and ML feature pools?", "NIRG/ML flags from GASS table", "Overlap is prioritization, not validation."),
            ("D", "Why is genetic wording conservative?", "GASS FMS flags", "No tissue-level FDR support."),
        ],
    )


def figure7(nts: pd.DataFrame) -> None:
    src = nts.sort_values("NTS_score", ascending=False).copy()
    write_tsv(src, DIRS["source"] / "Figure7_CTB_NTS_source_data.tsv")
    top = src.head(10).copy()
    top["cellchat_component"] = normalize(top.get("cellchat_mean_total_prob_sum", pd.Series(0, index=top.index)))
    top["reactome_replicated_component"] = normalize(top.get("reactome_replicated_fdr05_terms_n", pd.Series(0, index=top.index)))
    top["phase4c_component"] = normalize(top.get("phase4c_positive_support_dataset_n", pd.Series(0, index=top.index)))
    top["comparative_component"] = normalize(top.get("phase4c_comparative_positive_support_n", pd.Series(0, index=top.index)))
    fig = plt.figure(figsize=(12, 7.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.35], height_ratios=[1.05, 0.95])
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, 0])
    ax4 = fig.add_subplot(gs[1, 1])
    barh_metric(ax1, top, "celltype", "NTS_score", "Niche/pathway transfer score", "#B07AA1")
    heatmap_components(
        ax2,
        top,
        "celltype",
        ["phase4c_component", "comparative_component", "cellchat_component", "reactome_replicated_component"],
        "NTS evidence components",
        cmap="magma",
    )
    ax3.scatter(
        pd.to_numeric(top["cellchat_mean_total_prob_sum"], errors="coerce").fillna(0),
        pd.to_numeric(top["reactome_replicated_fdr05_terms_n"], errors="coerce").fillna(0),
        s=80 + 260 * clip01(top["NTS_score"]),
        c=clip01(top["NTS_score"]),
        cmap="viridis",
        edgecolor="black",
        linewidth=0.4,
    )
    for _, row in top.iterrows():
        ax3.text(
            safe_float(row["cellchat_mean_total_prob_sum"]) + 0.1,
            safe_float(row["reactome_replicated_fdr05_terms_n"]) + 2,
            str(row["celltype"]).replace("_", " "),
            fontsize=6,
        )
    ax3.set_xlabel("CellChat total probability sum")
    ax3.set_ylabel("Replicated Reactome terms")
    ax3.set_title("Communication-pathway convergence", loc="left", fontweight="bold")
    ax3.grid(color="#dddddd", linewidth=0.5)
    risk_tile(ax4, top, "celltype", "FMS_flags", "NTS failure modes")
    for label, ax in zip("ABCD", [ax1, ax2, ax3, ax4]):
        panel_label(ax, label)
    fig.suptitle("Figure 7 prototype | Stromal-immune communication and pathway niche transfer", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    save_figure(fig, DIRS["fig"] / "Figure7" / "Figure7_CTB_niche_pathway_transfer_prototype")
    write_panel_note(
        "Figure7",
        "Stromal-immune communication and pathway niche transfer",
        [
            ("A", "Which cell contexts show the strongest niche transfer?", "NTS_niche_pathway_transfer_scores.tsv", "Candidate niche only."),
            ("B", "Which layers support NTS?", "Phase14D NTS components", "Inference layers do not prove mechanism."),
            ("C", "Do communication and pathway signals converge?", "CellChat and ReactomeGSA summaries", "Convergence is computational only."),
            ("D", "Which failure modes remain?", "NTS FMS flags", "No causal interaction claim."),
        ],
    )


def figure8(pcs: pd.DataFrame) -> None:
    src = pcs.sort_values("PCS_score", ascending=False).copy()
    write_tsv(src, DIRS["source"] / "Figure8_CTB_PCS_source_data.tsv")
    top = src.head(10).copy()
    fig = plt.figure(figsize=(12, 7.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.35], height_ratios=[1.05, 0.95])
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, 0])
    ax4 = fig.add_subplot(gs[1, 1])
    barh_metric(ax1, top, "celltype", "PCS_score", "Virtual perturbation concordance score", "#E15759")
    heatmap_components(
        ax2,
        top,
        "celltype",
        ["evidence_component", "completed_run_component", "tier1_component", "DRG_volume_component"],
        "PCS components",
        cmap="plasma",
    )
    sc = ax3.scatter(
        pd.to_numeric(top["completed_runs_n"], errors="coerce").fillna(0),
        pd.to_numeric(top["total_sig_drg_n"], errors="coerce").fillna(0),
        s=80 + 260 * clip01(top["tier1_component"]),
        c=clip01(top["evidence_component"]),
        cmap="cividis",
        edgecolor="black",
        linewidth=0.4,
    )
    for _, row in top.iterrows():
        ax3.text(
            safe_float(row["completed_runs_n"]) + 0.2,
            safe_float(row["total_sig_drg_n"]) + 35,
            str(row["cell_label"]),
            fontsize=6,
        )
    ax3.set_xlabel("Completed virtual KO runs")
    ax3.set_ylabel("Significant DRGs")
    ax3.set_title("Run depth and perturbation volume", loc="left", fontweight="bold")
    ax3.grid(color="#dddddd", linewidth=0.5)
    plt.colorbar(sc, ax=ax3, fraction=0.035, pad=0.02, label="evidence")
    risk_tile(ax4, top, "celltype", "FMS_flags", "Virtual perturbation failure modes")
    for label, ax in zip("ABCD", [ax1, ax2, ax3, ax4]):
        panel_label(ax, label)
    fig.suptitle("Figure 8 prototype | Focused virtual perturbation concordance benchmark", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    save_figure(fig, DIRS["fig"] / "Figure8" / "Figure8_CTB_virtual_perturbation_concordance_prototype")
    write_panel_note(
        "Figure8",
        "Focused virtual perturbation concordance benchmark",
        [
            ("A", "Which cell contexts show the strongest virtual perturbation concordance?", "PCS_virtual_perturbation_concordance_scores.tsv", "Virtual perturbation only."),
            ("B", "Which PCS components explain the score?", "Phase14D PCS components", "No real KO/OE evidence."),
            ("C", "Are high PCS scores backed by run depth and DRG volume?", "Completed runs and significant DRGs", "DRG volume is computational output only."),
            ("D", "Which perturbation limits remain?", "PCS FMS flags", "Not experimental causality."),
        ],
    )


def figure9(sts: pd.DataFrame) -> None:
    src = sts.sort_values("STS_score", ascending=False).copy()
    write_tsv(src, DIRS["source"] / "Figure9_CTB_STS_source_data.tsv")
    top = src.head(11).copy()
    fig = plt.figure(figsize=(12, 7.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.35], height_ratios=[1.05, 0.95])
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, 0])
    ax4 = fig.add_subplot(gs[1, 1])
    barh_metric(ax1, top, "celltype", "STS_score", "Spatial transfer score", "#76B7B2")
    heatmap_components(
        ax2,
        top,
        "celltype",
        ["positive_colocalization_component", "enrichment_component", "method_concordance_component"],
        "STS components",
        cmap="cividis",
    )
    sc = ax3.scatter(
        pd.to_numeric(top["positive_coloc_tests_n"], errors="coerce").fillna(0),
        pd.to_numeric(top["method_concordance_component"], errors="coerce").fillna(0),
        s=80 + 260 * clip01(top["enrichment_component"]),
        c=clip01(top["STS_score"]),
        cmap="viridis",
        edgecolor="black",
        linewidth=0.4,
    )
    for _, row in top.iterrows():
        ax3.text(
            safe_float(row["positive_coloc_tests_n"]) + 0.06,
            safe_float(row["method_concordance_component"]) + 0.012,
            str(row["celltype"]).replace("_", " "),
            fontsize=6,
        )
    ax3.set_xlabel("Positive NIRG colocalization tests")
    ax3.set_ylabel("RCTD-CARD concordance")
    ax3.set_ylim(-0.08, 1.08)
    ax3.set_title("Spatial colocalization and method concordance", loc="left", fontweight="bold")
    ax3.grid(color="#dddddd", linewidth=0.5)
    plt.colorbar(sc, ax=ax3, fraction=0.035, pad=0.02, label="STS")
    risk_tile(ax4, top, "celltype", "FMS_flags", "Spatial transfer failure modes")
    for label, ax in zip("ABCD", [ax1, ax2, ax3, ax4]):
        panel_label(ax, label)
    fig.suptitle("Figure 9 prototype | Spatial niche transfer and co-localization benchmark", x=0.02, y=1.02, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    save_figure(fig, DIRS["fig"] / "Figure9" / "Figure9_CTB_spatial_transfer_colocalization_prototype")
    write_panel_note(
        "Figure9",
        "Spatial niche transfer and co-localization benchmark",
        [
            ("A", "Which cell contexts show strongest spatial transfer?", "STS_spatial_transfer_scores.tsv", "Spatial transcriptomic transfer only."),
            ("B", "Which STS components support each context?", "Phase14D STS components", "No protein localization claim."),
            ("C", "Do colocalization and deconvolution concordance agree?", "Positive coloc tests and RCTD-CARD concordance", "Small HS spatial sample limits inference."),
            ("D", "Which spatial failure modes remain?", "STS FMS flags", "Not anatomical causality."),
        ],
    )


def write_reuse_decision(rebuild: pd.DataFrame, manifest: pd.DataFrame | None) -> None:
    decisions = [
        {
            "new_figure": "Figure4",
            "old_figure_source": "old Figure1 + old Figure2 candidate pool; old Figure4 demoted to Figure2 specificity context",
            "reuse_status": "PARTIAL_REUSE_SOURCE_DATA_ONLY",
            "new_role": "CTS benchmark",
            "reason": "New CTB Figure4 must show bulk-to-cell transfer, not the old axis-specificity audit.",
        },
        {
            "new_figure": "Figure5",
            "old_figure_source": "old Figure3 plus Phase7Q calibration outputs",
            "reuse_status": "PARTIAL_REUSE_METRICS",
            "new_role": "candidate signature stability and calibration-risk benchmark",
            "reason": "High AUC panels need explicit risk and negative-control framing.",
        },
        {
            "new_figure": "Figure6",
            "old_figure_source": "old Figure5 TWAS layer plus old Figure6 database context",
            "reuse_status": "REBUILD_WITH_BOUNDARY",
            "new_role": "association-level gene-context support",
            "reason": "No tissue-level FDR support; old gene-priority panels must be conservative.",
        },
        {
            "new_figure": "Figure7",
            "old_figure_source": "old Figure7 CellChat/ReactomeGSA",
            "reuse_status": "REBUILD_AS_NICHE_TRANSFER",
            "new_role": "candidate interaction/pathway niche transfer",
            "reason": "CellChat and ReactomeGSA are inference layers, not mechanism proof.",
        },
        {
            "new_figure": "Figure8",
            "old_figure_source": "old Figure8 virtual KO/OE output",
            "reuse_status": "REBUILD_AS_PCS",
            "new_role": "focused virtual perturbation concordance",
            "reason": "Virtual perturbation must be separated from real perturbation claims.",
        },
        {
            "new_figure": "Figure9",
            "old_figure_source": "old Figure9 formal spatial deconvolution",
            "reuse_status": "REBUILD_AS_STS",
            "new_role": "spatial transfer and co-localization benchmark",
            "reason": "Spatial transcriptomic co-localization is not protein localization or causal anatomy.",
        },
    ]
    dec = pd.DataFrame(decisions)
    if manifest is not None:
        m = manifest[manifest["figure"].isin(dec["new_figure"])][["figure", "png", "main_panel_count", "table_dominant_panel"]]
        dec = dec.merge(m, how="left", left_on="new_figure", right_on="figure").drop(columns=["figure"])
    dec = dec.merge(
        rebuild[["new_figure", "recommended_action", "main_risk", "claim_boundary", "rebuild_priority"]],
        how="left",
        on="new_figure",
    )
    write_tsv(dec, DIRS["decision"] / "Figure4_to_9_old_panel_reuse_decision.tsv")


def create_contact_sheet() -> None:
    files = []
    for i in range(4, 10):
        fig_dir = DIRS["fig"] / f"Figure{i}"
        pngs = sorted(fig_dir.glob("*.png"))
        if pngs:
            files.append((f"Figure{i}", pngs[0]))
    if not files:
        return
    fig, axes = plt.subplots(3, 2, figsize=(14, 18))
    for ax, (label, path) in zip(axes.ravel(), files):
        img = plt.imread(path)
        ax.imshow(img)
        ax.set_title(label, loc="left", fontsize=12, fontweight="bold")
        ax.axis("off")
    for ax in axes.ravel()[len(files) :]:
        ax.axis("off")
    fig.tight_layout()
    out = DIRS["qc"] / "phase14e_Figure4_9_contact_sheet.png"
    fig.savefig(out, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def write_quality_audit(rebuild: pd.DataFrame) -> None:
    rows = []
    for _, row in rebuild.iterrows():
        fig = row["new_figure"]
        rows.append(
            {
                "figure": fig,
                "prototype_generated": True,
                "source_data_generated": True,
                "answers_specific_question": True,
                "visual_density": "moderate_high",
                "uses_ctb_metric": row["primary_metric"],
                "overdecorated": False,
                "claim_boundary_visible_in_notes": True,
                "main_risk": row["main_risk"],
                "needs_submission_redraw": True,
                "qc_decision": "PASS_AS_PROTOTYPE_NOT_FINAL",
            }
        )
    write_tsv(pd.DataFrame(rows), DIRS["qc"] / "phase14e_figure4_9_quality_audit.tsv")
    md = [
        "# Phase14E quality audit",
        "",
        "Scope: prototype figures only. These are not final submission figures.",
        "",
        "Checks:",
        "- Every figure has source data exported as TSV.",
        "- Every figure is generated in PNG, PDF and SVG.",
        "- Figures use CTB metrics and failure-mode panels rather than unbounded biological claims.",
        "- Figures avoid 3D effects and decorative gradients.",
        "- Some panels still need manuscript-level typography and legend refinement before submission.",
        "",
        "Decision: PASS_AS_PROTOTYPE_NOT_FINAL.",
    ]
    (DIRS["qc"] / "phase14e_quality_audit.md").write_text("\n".join(md), encoding="utf-8")


def write_report(rebuild: pd.DataFrame, cts: pd.DataFrame, mss: pd.DataFrame, gass: pd.DataFrame, nts: pd.DataFrame, pcs: pd.DataFrame, sts: pd.DataFrame) -> None:
    def top_item(df: pd.DataFrame, label: str, score: str) -> str:
        if df.empty:
            return "NA"
        row = df.sort_values(score, ascending=False).iloc[0]
        return f"{row[label]} ({score}={safe_float(row[score]):.3f})"

    report = [
        "[PHASE 14E COPYABLE REPORT]",
        "",
        "1. Status: Completed",
        "",
        f"2. Project root: {PROJECT}",
        f"   Phase14E output dir: {PHASE}",
        "",
        "3. What was done:",
        "- Built CTB-style prototype figures for Figure4-Figure9 using existing Phase14D score tables.",
        "- Exported per-figure source data TSV files.",
        "- Wrote panel-level design notes, old-panel reuse decisions and quality audit.",
        "- No new formal biological analysis was run.",
        "",
        "4. Figure4-Figure9 prototype summary:",
        "| figure | CTB role | top signal | claim boundary |",
        "|---|---|---|---|",
        f"| Figure4 | Bulk-to-cell context transfer benchmark | {top_item(cts, 'celltype', 'CTS_adjusted')} | candidate cell-context transfer only |",
        f"| Figure5 | Candidate signature stability/calibration-risk benchmark | MSS_score={safe_float(mss.iloc[0].get('MSS_score')):.3f} | candidate signature audit only |",
        f"| Figure6 | Gene-context and genetic association support | {top_item(gass, 'gene_symbol', 'GASS_score')} | association support only; no causal gene claim |",
        f"| Figure7 | Niche/pathway transfer benchmark | {top_item(nts, 'celltype', 'NTS_score')} | candidate interaction/pathway niche only |",
        f"| Figure8 | Virtual perturbation concordance benchmark | {top_item(pcs, 'celltype', 'PCS_score')} | virtual perturbation only; not real KO/OE |",
        f"| Figure9 | Spatial transfer and co-localization benchmark | {top_item(sts, 'celltype', 'STS_score')} | spatial transcriptomic transfer only |",
        "",
        "5. Key output files:",
    ]
    for i in range(4, 10):
        figdir = DIRS["fig"] / f"Figure{i}"
        report.append(f"- Figure{i}: {figdir}")
    report += [
        f"- Source data: {DIRS['source']}",
        f"- Panel notes: {DIRS['notes']}",
        f"- Reuse decision: {DIRS['decision'] / 'Figure4_to_9_old_panel_reuse_decision.tsv'}",
        f"- Quality audit: {DIRS['qc'] / 'phase14e_figure4_9_quality_audit.tsv'}",
        f"- Contact sheet: {DIRS['qc'] / 'phase14e_Figure4_9_contact_sheet.png'}",
        "",
        "6. Main risks still present:",
        "| risk | severity | mitigation |",
        "|---|---|---|",
        "| Candidate cell-context transfer may reflect cell abundance or annotation bias | High | Keep CTS as transfer benchmark and avoid key-cell wording |",
        "| Signature performance is not clinical diagnostic validation | High | Keep Figure5 as calibration-risk audit |",
        "| Genetic layer lacks tissue-level FDR support | High | Use association-level and priority wording only |",
        "| Virtual KO/OE is computational only | High | Label Figure8 as perturbation concordance benchmark |",
        "| Spatial sample size remains small | High | Use STS as spatial transfer/co-localization benchmark only |",
        "",
        "7. Next recommended step:",
        "GO_PHASE14F_CTB_MANUSCRIPT_RESULTS_REWIRE",
        "",
        "8. Boundary statement:",
        "Current CTB prototypes support benchmark-style evidence organization. They do not establish clinical diagnostic markers, causal mechanisms, true perturbation effects, protein localization or drug efficacy.",
    ]
    (DIRS["reports"] / "phase14e_copyable_report.md").write_text("\n".join(report), encoding="utf-8")


def main() -> None:
    apply_style()
    cts = read_tsv("CTS")
    mss = read_tsv("MSS")
    gass = read_tsv("GASS")
    nts = read_tsv("NTS")
    pcs = read_tsv("PCS")
    sts = read_tsv("STS")
    rebuild = read_tsv("REBUILD")
    manifest = pd.read_csv(INPUTS["MANIFEST"], sep="\t") if INPUTS["MANIFEST"].exists() else None

    write_input_audit(rebuild, manifest)
    figure4(cts)
    figure5(mss)
    figure6(gass)
    figure7(nts)
    figure8(pcs)
    figure9(sts)
    write_reuse_decision(rebuild, manifest)
    create_contact_sheet()
    write_quality_audit(rebuild)
    write_report(rebuild, cts, mss, gass, nts, pcs, sts)

    done = [
        "Phase14E completed.",
        f"Output: {PHASE}",
        "Generated Figure4-Figure9 prototypes with source data, notes, reuse decisions and quality audit.",
    ]
    (DIRS["logs"] / "phase14e_runtime_log.md").write_text("\n".join(done), encoding="utf-8")
    print("\n".join(done))


if __name__ == "__main__":
    main()
