from __future__ import annotations

import math
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec


PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT.parents[0]
DATA_ROOT = Path("__DATA_ROOT__")

RCTD_DIR = PROJECT / "04_rctd"
CARD_DIR = PROJECT / "05_card"
CONSENSUS_DIR = PROJECT / "07_consensus"
SOURCE_DIR = PROJECT / "08_figure9b_source_data"
FIG_DIR = PROJECT / "09_figures"
PANEL_DIR = FIG_DIR / "panels"
REPORT_DIR = PROJECT / "10_reports"
LOG_DIR = PROJECT / "99_logs"

EXT_SOURCE_DIR = DATA_ROOT / "03_figure_source_data" / "Figure9B_formal_deconvolution"
EXT_FIG_DIR = DATA_ROOT / "04_figures" / "Figure9B_formal_deconvolution"

SPOT_SCORE_FILE = (
    ROOT
    / "34_phase9_spatial_benchmark"
    / "03_spatial_benchmark"
    / "GSE249729_spot_module_scores.tsv"
)
REFERENCE_SAMPLING_FILE = PROJECT / "03_reference_build" / "GSE175990_reference_celltype_sampling.tsv"
REFERENCE_AUDIT_FILE = PROJECT / "01_input_audit" / "phase9b_reference_input_audit.tsv"
FIG7_EVIDENCE_FILE = (
    ROOT
    / "22_phase5b_figure7_reactomegsa_assembly"
    / "05_source_data"
    / "Figure7E_integrated_evidence_source_data.tsv"
)

SAMPLES = ["HS1", "HS2", "Normal1"]
GROUP_MAP = {"HS1": "HS_lesional", "HS2": "HS_lesional", "Normal1": "Normal_control"}
SCORE_COLS = ["NIRG_core_score", "NIRG_extended_score", "ML_candidate_score"]

CELLTYPE_ORDER = [
    "keratinocytes",
    "fibroblasts",
    "macrophages_monocytes",
    "dendritic_cells",
    "T_cells_NK",
    "B_cells_plasma",
    "endothelial_cells",
    "mast_cells",
    "neutrophils",
    "smooth_muscle_pericytes",
    "melanocytes",
]


plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.linewidth": 0.8,
        "axes.edgecolor": "#333333",
        "xtick.color": "#333333",
        "ytick.color": "#333333",
        "text.color": "#222222",
    }
)


def ensure_dirs() -> None:
    for path in [
        CONSENSUS_DIR,
        SOURCE_DIR,
        FIG_DIR,
        PANEL_DIR,
        REPORT_DIR,
        LOG_DIR,
        EXT_SOURCE_DIR,
        EXT_FIG_DIR,
    ]:
        path.mkdir(parents=True, exist_ok=True)


def read_prop(sample: str, method: str) -> pd.DataFrame:
    base = RCTD_DIR if method == "RCTD" else CARD_DIR
    path = base / sample / f"{sample}_{method}_celltype_proportions.tsv"
    df = pd.read_csv(path, sep="\t")
    if "spot_id" not in df.columns:
        raise ValueError(f"Missing spot_id column in {path}")
    long = df.melt(id_vars="spot_id", var_name="celltype", value_name="proportion")
    long["sample_id"] = sample
    long["method"] = method
    long["barcode"] = long["spot_id"].str.replace(f"^{sample}_", "", regex=True)
    long["group"] = GROUP_MAP.get(sample, "unknown")
    long["proportion"] = pd.to_numeric(long["proportion"], errors="coerce")
    return long


def read_status() -> pd.DataFrame:
    frames = []
    rctd_status = RCTD_DIR / "phase9b_RCTD_method_status.tsv"
    card_status = CARD_DIR / "phase9b_CARD_method_status.tsv"
    if rctd_status.exists():
        df = pd.read_csv(rctd_status, sep="\t")
        df["method_family"] = "RCTD"
        frames.append(df)
    if card_status.exists():
        df = pd.read_csv(card_status, sep="\t")
        df["method_family"] = "CARD"
        frames.append(df)
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True, sort=False)


def bh_adjust(p: pd.Series) -> pd.Series:
    p = pd.to_numeric(p, errors="coerce")
    out = pd.Series(np.nan, index=p.index, dtype=float)
    valid = p.dropna()
    if valid.empty:
        return out
    order = valid.sort_values().index
    n = len(order)
    vals = valid.loc[order].to_numpy()
    adj = vals * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0, 1)
    out.loc[order] = adj
    return out


def corr_pair(x: pd.Series, y: pd.Series) -> tuple[float, float, float, float, int]:
    xy = pd.concat([x, y], axis=1).dropna()
    n = len(xy)
    if n < 10 or xy.iloc[:, 0].nunique() < 3 or xy.iloc[:, 1].nunique() < 3:
        return np.nan, np.nan, np.nan, np.nan, n
    pearson_r, pearson_p = stats.pearsonr(xy.iloc[:, 0], xy.iloc[:, 1])
    spearman_r, spearman_p = stats.spearmanr(xy.iloc[:, 0], xy.iloc[:, 1])
    return pearson_r, pearson_p, spearman_r, spearman_p, n


def load_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    prop_frames = []
    for sample in SAMPLES:
        prop_frames.append(read_prop(sample, "RCTD"))
        prop_frames.append(read_prop(sample, "CARD"))
    prop = pd.concat(prop_frames, ignore_index=True)

    spot = pd.read_csv(SPOT_SCORE_FILE, sep="\t")
    spot["spot_id"] = spot["sample_id"].astype(str) + "_" + spot["barcode"].astype(str)
    for col in SCORE_COLS + ["x", "y", "nCount_spatial", "nFeature_spatial"]:
        if col in spot.columns:
            spot[col] = pd.to_numeric(spot[col], errors="coerce")
    status = read_status()
    return prop, spot, status


def build_consensus(prop: pd.DataFrame, spot: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    prop.to_csv(CONSENSUS_DIR / "phase9b_method_celltype_proportions_long.tsv", sep="\t", index=False)

    pivot = (
        prop.pivot_table(
            index=["sample_id", "spot_id", "barcode", "group", "celltype"],
            columns="method",
            values="proportion",
            aggfunc="mean",
        )
        .reset_index()
        .rename_axis(None, axis=1)
    )
    method_cols = [c for c in ["RCTD", "CARD"] if c in pivot.columns]
    pivot["methods_available_n"] = pivot[method_cols].notna().sum(axis=1)
    pivot["consensus_proportion"] = pivot[method_cols].mean(axis=1, skipna=True)
    pivot["consensus_type"] = np.where(
        pivot["methods_available_n"] >= 2, "RCTD_CARD_mean", "single_method_available"
    )
    pivot.to_csv(CONSENSUS_DIR / "phase9b_consensus_celltype_abundance_long.tsv", sep="\t", index=False)

    joined = pivot.merge(
        spot[
            [
                "sample_id",
                "spot_id",
                "barcode",
                "group",
                "x",
                "y",
                "nCount_spatial",
                "nFeature_spatial",
            ]
            + SCORE_COLS
        ],
        on=["sample_id", "spot_id", "barcode", "group"],
        how="left",
    )
    joined.to_csv(CONSENSUS_DIR / "phase9b_consensus_with_spatial_scores_long.tsv", sep="\t", index=False)
    return pivot, joined


def summarize_abundance(consensus: pd.DataFrame) -> pd.DataFrame:
    method_long = consensus.melt(
        id_vars=["sample_id", "spot_id", "barcode", "group", "celltype"],
        value_vars=[c for c in ["RCTD", "CARD", "consensus_proportion"] if c in consensus.columns],
        var_name="method",
        value_name="proportion",
    ).dropna(subset=["proportion"])
    method_long["method"] = method_long["method"].replace({"consensus_proportion": "Consensus"})
    summary = (
        method_long.groupby(["method", "sample_id", "group", "celltype"], as_index=False)
        .agg(
            spots_n=("proportion", "size"),
            mean_proportion=("proportion", "mean"),
            median_proportion=("proportion", "median"),
            p90_proportion=("proportion", lambda x: np.nanpercentile(x, 90)),
            spots_above_0_10=("proportion", lambda x: int(np.sum(x > 0.10))),
            spots_above_0_25=("proportion", lambda x: int(np.sum(x > 0.25))),
        )
        .sort_values(["method", "sample_id", "mean_proportion"], ascending=[True, True, False])
    )
    summary.to_csv(CONSENSUS_DIR / "phase9b_celltype_abundance_summary.tsv", sep="\t", index=False)
    return summary


def method_concordance(consensus: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (sample, celltype), sub in consensus.groupby(["sample_id", "celltype"]):
        if "RCTD" not in sub or "CARD" not in sub:
            continue
        pearson_r, pearson_p, spearman_r, spearman_p, n = corr_pair(sub["RCTD"], sub["CARD"])
        rows.append(
            {
                "sample_id": sample,
                "group": GROUP_MAP.get(sample, "unknown"),
                "celltype": celltype,
                "common_spots_n": n,
                "pearson_r_RCTD_vs_CARD": pearson_r,
                "pearson_p": pearson_p,
                "spearman_r_RCTD_vs_CARD": spearman_r,
                "spearman_p": spearman_p,
            }
        )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["pearson_q"] = out.groupby("sample_id", group_keys=False)["pearson_p"].apply(bh_adjust)
        out["spearman_q"] = out.groupby("sample_id", group_keys=False)["spearman_p"].apply(bh_adjust)
    out.to_csv(CONSENSUS_DIR / "phase9b_RCTD_CARD_method_concordance.tsv", sep="\t", index=False)
    return out


def colocalization(joined: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (sample, celltype), sub in joined.groupby(["sample_id", "celltype"]):
        for score in SCORE_COLS:
            pearson_r, pearson_p, spearman_r, spearman_p, n = corr_pair(
                sub["consensus_proportion"], sub[score]
            )
            rows.append(
                {
                    "sample_id": sample,
                    "group": GROUP_MAP.get(sample, "unknown"),
                    "celltype": celltype,
                    "score_name": score,
                    "spots_n": n,
                    "pearson_r": pearson_r,
                    "pearson_p": pearson_p,
                    "spearman_r": spearman_r,
                    "spearman_p": spearman_p,
                }
            )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["pearson_q"] = out.groupby(["sample_id", "score_name"], group_keys=False)["pearson_p"].apply(
            bh_adjust
        )
        out["spearman_q"] = out.groupby(["sample_id", "score_name"], group_keys=False)[
            "spearman_p"
        ].apply(bh_adjust)
    out.to_csv(CONSENSUS_DIR / "phase9b_NIRG_celltype_colocalization.tsv", sep="\t", index=False)
    return out


def enrichment(joined: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (sample, celltype), sub in joined.groupby(["sample_id", "celltype"]):
        for score in SCORE_COLS:
            s = sub[score].dropna()
            if len(s) < 20:
                continue
            threshold = s.quantile(0.75)
            top = sub[sub[score] >= threshold]["consensus_proportion"].dropna()
            rest = sub[sub[score] < threshold]["consensus_proportion"].dropna()
            if top.empty or rest.empty:
                continue
            rows.append(
                {
                    "sample_id": sample,
                    "group": GROUP_MAP.get(sample, "unknown"),
                    "celltype": celltype,
                    "score_name": score,
                    "top_quartile_threshold": threshold,
                    "top_spots_n": len(top),
                    "rest_spots_n": len(rest),
                    "mean_top_quartile_proportion": top.mean(),
                    "mean_rest_proportion": rest.mean(),
                    "delta_top_minus_rest": top.mean() - rest.mean(),
                    "ratio_top_over_rest": top.mean() / rest.mean() if rest.mean() > 0 else np.nan,
                }
            )
    out = pd.DataFrame(rows)
    out.to_csv(CONSENSUS_DIR / "phase9b_NIRG_high_spot_celltype_enrichment.tsv", sep="\t", index=False)
    return out


def input_summary(status: pd.DataFrame, spot: pd.DataFrame) -> pd.DataFrame:
    ref = pd.read_csv(REFERENCE_SAMPLING_FILE, sep="\t") if REFERENCE_SAMPLING_FILE.exists() else pd.DataFrame()
    ref_audit = pd.read_csv(REFERENCE_AUDIT_FILE, sep="\t") if REFERENCE_AUDIT_FILE.exists() else pd.DataFrame()
    rows = []
    if not ref.empty:
        rows.append(
            {
                "component": "scRNA reference",
                "source": "GSE175990 annotated object",
                "n": int(ref["cells_selected"].sum()),
                "detail": f"{ref.shape[0]} annotated cell types before RCTD/CARD rare-cell filtering",
            }
        )
        if "schwann_glial" in ref["celltype"].values:
            cells = int(ref.loc[ref["celltype"] == "schwann_glial", "cells_selected"].iloc[0])
            rows.append(
                {
                    "component": "rare reference population",
                    "source": "GSE175990 schwann_glial",
                    "n": cells,
                    "detail": "Excluded from RCTD/CARD because spacexr requires at least 25 cells per reference cell type.",
                }
            )
    for sample, sub in spot.groupby("sample_id"):
        rows.append(
            {
                "component": "spatial sample",
                "source": f"GSE249729 {sample}",
                "n": int(sub.shape[0]),
                "detail": f"group={GROUP_MAP.get(sample, 'unknown')}; in_tissue spots with NIRG/ML scores",
            }
        )
    if not status.empty:
        for _, row in status.iterrows():
            rows.append(
                {
                    "component": "deconvolution method",
                    "source": f"{row.get('method_family', row.get('method', 'method'))} {row.get('sample_id', '')}",
                    "n": row.get("spots", row.get("message", "")),
                    "detail": f"status={row.get('status', '')}; message={row.get('message', '')}",
                }
            )
    if not ref_audit.empty:
        rows.append(
            {
                "component": "input audit",
                "source": "phase9b_reference_input_audit.tsv",
                "n": int(ref_audit.shape[0]),
                "detail": "Reference and spatial inputs were audited before formal deconvolution.",
            }
        )
    out = pd.DataFrame(rows)
    out.to_csv(SOURCE_DIR / "Figure9B_A_reference_input_source_data.tsv", sep="\t", index=False)
    return out


def write_source_data(
    input_df: pd.DataFrame,
    abundance: pd.DataFrame,
    joined: pd.DataFrame,
    coloc: pd.DataFrame,
    enrich: pd.DataFrame,
    concord: pd.DataFrame,
) -> None:
    abundance.to_csv(SOURCE_DIR / "Figure9B_B_abundance_summary_source_data.tsv", sep="\t", index=False)
    map_cols = [
        "sample_id",
        "group",
        "spot_id",
        "barcode",
        "x",
        "y",
        "celltype",
        "RCTD",
        "CARD",
        "consensus_proportion",
    ] + SCORE_COLS
    joined[map_cols].to_csv(SOURCE_DIR / "Figure9B_C_spatial_map_source_data.tsv", sep="\t", index=False)
    coloc.to_csv(SOURCE_DIR / "Figure9B_D_colocalization_source_data.tsv", sep="\t", index=False)
    enrich.to_csv(SOURCE_DIR / "Figure9B_E_NIRG_high_enrichment_source_data.tsv", sep="\t", index=False)
    concord.to_csv(SOURCE_DIR / "Figure9B_F_method_concordance_source_data.tsv", sep="\t", index=False)

    for file in SOURCE_DIR.glob("Figure9B_*_source_data.tsv"):
        shutil.copy2(file, EXT_SOURCE_DIR / file.name)
    for file in CONSENSUS_DIR.glob("phase9b_*.tsv"):
        shutil.copy2(file, EXT_SOURCE_DIR / file.name)


def plot_heatmap(ax, matrix: pd.DataFrame, title: str, cmap: str, vmin=None, vmax=None, cbar_label="") -> None:
    im = ax.imshow(matrix.to_numpy(dtype=float), aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_xticks(np.arange(matrix.shape[1]))
    ax.set_xticklabels(matrix.columns, rotation=35, ha="right", fontsize=7)
    ax.set_yticks(np.arange(matrix.shape[0]))
    ax.set_yticklabels(matrix.index, fontsize=7)
    ax.set_title(title, loc="left", fontsize=10, fontweight="bold")
    ax.tick_params(length=0)
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cbar.ax.tick_params(labelsize=7, length=2)
    if cbar_label:
        cbar.set_label(cbar_label, fontsize=7)
    for spine in ax.spines.values():
        spine.set_visible(False)


def selected_celltypes(coloc: pd.DataFrame, abundance: pd.DataFrame) -> list[str]:
    hs_coloc = coloc[
        (coloc["group"] == "HS_lesional")
        & (coloc["score_name"] == "NIRG_core_score")
        & coloc["spearman_r"].notna()
    ]
    ranked = (
        hs_coloc.groupby("celltype", as_index=False)
        .agg(mean_spearman=("spearman_r", "mean"), best_q=("spearman_q", "min"))
        .sort_values(["mean_spearman", "best_q"], ascending=[False, True])
    )
    out = ranked.head(3)["celltype"].tolist()
    if len(out) < 3:
        fallback = (
            abundance[(abundance["method"] == "Consensus") & (abundance["group"] == "HS_lesional")]
            .groupby("celltype", as_index=False)["mean_proportion"]
            .mean()
            .sort_values("mean_proportion", ascending=False)["celltype"]
            .tolist()
        )
        for ct in fallback:
            if ct not in out:
                out.append(ct)
            if len(out) == 3:
                break
    return out[:3]


def plot_spatial(ax, df: pd.DataFrame, value: str, title: str, cmap: str, s: float = 3.0) -> None:
    sc = ax.scatter(df["x"], -df["y"], c=df[value], s=s, cmap=cmap, linewidths=0, rasterized=True)
    ax.set_aspect("equal")
    ax.set_title(title, loc="left", fontsize=9, fontweight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    cb = plt.colorbar(sc, ax=ax, fraction=0.046, pad=0.02)
    cb.ax.tick_params(labelsize=6, length=2)


def make_main_figure(
    input_df: pd.DataFrame,
    abundance: pd.DataFrame,
    joined: pd.DataFrame,
    coloc: pd.DataFrame,
    enrich: pd.DataFrame,
    concord: pd.DataFrame,
) -> None:
    fig = plt.figure(figsize=(13.5, 10), constrained_layout=False)
    gs = gridspec.GridSpec(3, 3, figure=fig, width_ratios=[1.05, 1.1, 1.05], height_ratios=[0.9, 1.1, 1.05])

    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.axis("off")
    status_lines = [
        "Formal spatial deconvolution",
        "Reference: GSE175990 scRNA",
        "Spatial: GSE249729 Visium-like spots",
        "Methods: RCTD + CARD",
        "Consensus: mean of available methods",
        "Boundary: co-localization, not causality",
    ]
    ax_a.text(0.0, 0.98, "A  Input and method gate", fontsize=10, fontweight="bold", va="top")
    for i, line in enumerate(status_lines):
        ax_a.text(0.02, 0.82 - i * 0.10, line, fontsize=8, va="top")
    if not input_df.empty:
        sample_rows = input_df[input_df["component"] == "spatial sample"][["source", "n"]]
        y0 = 0.16
        for j, (_, row) in enumerate(sample_rows.iterrows()):
            ax_a.text(0.02, y0 - j * 0.065, f"{row['source']}: {row['n']} spots", fontsize=7)

    ax_b = fig.add_subplot(gs[0, 1])
    bmat = (
        abundance[abundance["method"] == "Consensus"]
        .pivot_table(index="celltype", columns="sample_id", values="mean_proportion", aggfunc="mean")
        .reindex(index=CELLTYPE_ORDER, columns=SAMPLES)
        .dropna(how="all")
    )
    plot_heatmap(ax_b, bmat, "B  Mean cell-type proportions", "YlGnBu", vmin=0, cbar_label="mean")

    ax_c = fig.add_subplot(gs[0, 2])
    cmat = (
        concord.pivot_table(
            index="celltype", columns="sample_id", values="spearman_r_RCTD_vs_CARD", aggfunc="mean"
        )
        .reindex(index=CELLTYPE_ORDER, columns=SAMPLES)
        .dropna(how="all")
    )
    plot_heatmap(ax_c, cmat, "C  RCTD-CARD concordance", "vlag" if False else "coolwarm", vmin=-1, vmax=1, cbar_label="rho")

    hs1_score = (
        joined[(joined["sample_id"] == "HS1") & (joined["celltype"] == CELLTYPE_ORDER[0])]
        .drop_duplicates("spot_id")
        .copy()
    )
    hs2_score = (
        joined[(joined["sample_id"] == "HS2") & (joined["celltype"] == CELLTYPE_ORDER[0])]
        .drop_duplicates("spot_id")
        .copy()
    )
    ax_d1 = fig.add_subplot(gs[1, 0])
    plot_spatial(ax_d1, hs1_score, "NIRG_core_score", "D  HS1 NIRG core score", "magma", s=3.2)
    ax_d2 = fig.add_subplot(gs[1, 1])
    plot_spatial(ax_d2, hs2_score, "NIRG_core_score", "HS2 NIRG core score", "magma", s=3.2)

    selected = selected_celltypes(coloc, abundance)
    focus_ct = selected[0] if selected else "fibroblasts"
    focus = joined[(joined["sample_id"] == "HS1") & (joined["celltype"] == focus_ct)].copy()
    ax_d3 = fig.add_subplot(gs[1, 2])
    plot_spatial(ax_d3, focus, "consensus_proportion", f"E  HS1 {focus_ct} consensus", "viridis", s=3.2)

    ax_e = fig.add_subplot(gs[2, 0])
    eplot = (
        coloc[
            (coloc["group"] == "HS_lesional")
            & (coloc["score_name"].isin(["NIRG_core_score", "NIRG_extended_score"]))
        ]
        .groupby(["celltype", "score_name"], as_index=False)["spearman_r"]
        .mean()
        .pivot(index="celltype", columns="score_name", values="spearman_r")
        .reindex(CELLTYPE_ORDER)
        .dropna(how="all")
    )
    plot_heatmap(ax_e, eplot, "F  HS deconvolution-score co-localization", "coolwarm", vmin=-1, vmax=1, cbar_label="rho")

    ax_f = fig.add_subplot(gs[2, 1:])
    top = enrich[
        (enrich["group"] == "HS_lesional") & (enrich["score_name"] == "NIRG_core_score")
    ].copy()
    top = (
        top.groupby("celltype", as_index=False)["delta_top_minus_rest"]
        .mean()
        .sort_values("delta_top_minus_rest", ascending=False)
        .head(9)
    )
    colors = ["#2B8CBE" if v >= 0 else "#D95F0E" for v in top["delta_top_minus_rest"]]
    ax_f.barh(top["celltype"], top["delta_top_minus_rest"], color=colors, height=0.72)
    ax_f.axvline(0, color="#333333", lw=0.8)
    ax_f.invert_yaxis()
    ax_f.set_xlabel("Mean abundance in NIRG-high spots minus remaining spots", fontsize=8)
    ax_f.set_title("G  NIRG-high spot enrichment of deconvolved cell types", loc="left", fontsize=10, fontweight="bold")
    ax_f.tick_params(axis="both", labelsize=7)
    ax_f.spines[["top", "right"]].set_visible(False)

    fig.text(0.01, 0.985, "Figure 9B formal spatial deconvolution consensus", fontsize=14, fontweight="bold", va="top")
    fig.text(
        0.01,
        0.958,
        "RCTD and CARD deconvolution of GSE249729 spatial transcriptomes using the GSE175990 scRNA reference; all claims limited to candidate spatial co-localization.",
        fontsize=8,
        va="top",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.945], w_pad=1.2, h_pad=1.2)
    for ext in ["png", "pdf", "svg", "tiff"]:
        out = FIG_DIR / f"Figure9B_formal_spatial_deconvolution.{ext}"
        fig.savefig(out, dpi=300 if ext in {"png", "tiff"} else None, bbox_inches="tight")
        shutil.copy2(out, EXT_FIG_DIR / out.name)
    plt.close(fig)

    make_panel_files(input_df, abundance, joined, coloc, enrich, concord, selected, focus_ct)


def make_panel_files(
    input_df: pd.DataFrame,
    abundance: pd.DataFrame,
    joined: pd.DataFrame,
    coloc: pd.DataFrame,
    enrich: pd.DataFrame,
    concord: pd.DataFrame,
    selected: list[str],
    focus_ct: str,
) -> None:
    panels = []

    fig, ax = plt.subplots(figsize=(4.2, 3.2))
    ax.axis("off")
    ax.text(0, 1, "A  Input and method gate", fontsize=10, fontweight="bold", va="top")
    text = "\n".join(
        [
            "Reference: GSE175990 scRNA",
            "Spatial: GSE249729 HS1, HS2, Normal1",
            "Methods: RCTD and CARD",
            "Consensus: spot-level mean",
            "Claim boundary: candidate co-localization",
        ]
    )
    ax.text(0.02, 0.82, text, fontsize=8, va="top")
    panels.append((fig, "Figure9B_A_input_method_gate"))

    fig, ax = plt.subplots(figsize=(4.6, 3.5))
    bmat = (
        abundance[abundance["method"] == "Consensus"]
        .pivot_table(index="celltype", columns="sample_id", values="mean_proportion", aggfunc="mean")
        .reindex(index=CELLTYPE_ORDER, columns=SAMPLES)
        .dropna(how="all")
    )
    plot_heatmap(ax, bmat, "B  Mean cell-type proportions", "YlGnBu", vmin=0, cbar_label="mean")
    panels.append((fig, "Figure9B_B_abundance_heatmap"))

    fig, ax = plt.subplots(figsize=(4.6, 3.5))
    cmat = (
        concord.pivot_table(
            index="celltype", columns="sample_id", values="spearman_r_RCTD_vs_CARD", aggfunc="mean"
        )
        .reindex(index=CELLTYPE_ORDER, columns=SAMPLES)
        .dropna(how="all")
    )
    plot_heatmap(ax, cmat, "C  RCTD-CARD concordance", "coolwarm", vmin=-1, vmax=1, cbar_label="rho")
    panels.append((fig, "Figure9B_C_method_concordance"))

    for sample in ["HS1", "HS2"]:
        fig, ax = plt.subplots(figsize=(4.0, 3.4))
        score = (
            joined[(joined["sample_id"] == sample) & (joined["celltype"] == CELLTYPE_ORDER[0])]
            .drop_duplicates("spot_id")
            .copy()
        )
        plot_spatial(ax, score, "NIRG_core_score", f"D  {sample} NIRG core score", "magma", s=3.2)
        panels.append((fig, f"Figure9B_D_{sample}_NIRG_core_spatial_map"))

    fig, ax = plt.subplots(figsize=(4.0, 3.4))
    focus = joined[(joined["sample_id"] == "HS1") & (joined["celltype"] == focus_ct)].copy()
    plot_spatial(ax, focus, "consensus_proportion", f"E  HS1 {focus_ct} consensus", "viridis", s=3.2)
    panels.append((fig, "Figure9B_E_focus_celltype_spatial_map"))

    fig, ax = plt.subplots(figsize=(4.6, 3.5))
    eplot = (
        coloc[
            (coloc["group"] == "HS_lesional")
            & (coloc["score_name"].isin(["NIRG_core_score", "NIRG_extended_score"]))
        ]
        .groupby(["celltype", "score_name"], as_index=False)["spearman_r"]
        .mean()
        .pivot(index="celltype", columns="score_name", values="spearman_r")
        .reindex(CELLTYPE_ORDER)
        .dropna(how="all")
    )
    plot_heatmap(ax, eplot, "F  HS deconvolution-score co-localization", "coolwarm", vmin=-1, vmax=1, cbar_label="rho")
    panels.append((fig, "Figure9B_F_colocalization_heatmap"))

    fig, ax = plt.subplots(figsize=(6.2, 3.5))
    top = enrich[(enrich["group"] == "HS_lesional") & (enrich["score_name"] == "NIRG_core_score")].copy()
    top = (
        top.groupby("celltype", as_index=False)["delta_top_minus_rest"]
        .mean()
        .sort_values("delta_top_minus_rest", ascending=False)
        .head(9)
    )
    colors = ["#2B8CBE" if v >= 0 else "#D95F0E" for v in top["delta_top_minus_rest"]]
    ax.barh(top["celltype"], top["delta_top_minus_rest"], color=colors, height=0.72)
    ax.axvline(0, color="#333333", lw=0.8)
    ax.invert_yaxis()
    ax.set_xlabel("Mean abundance delta", fontsize=8)
    ax.set_title("G  NIRG-high spot enrichment", loc="left", fontsize=10, fontweight="bold")
    ax.tick_params(axis="both", labelsize=7)
    ax.spines[["top", "right"]].set_visible(False)
    panels.append((fig, "Figure9B_G_NIRG_high_enrichment"))

    for fig, stem in panels:
        fig.tight_layout()
        for ext in ["png", "pdf", "svg"]:
            out = PANEL_DIR / f"{stem}.{ext}"
            fig.savefig(out, dpi=300 if ext == "png" else None, bbox_inches="tight")
            shutil.copy2(out, EXT_FIG_DIR / out.name)
        plt.close(fig)


def write_reports(
    input_df: pd.DataFrame,
    abundance: pd.DataFrame,
    coloc: pd.DataFrame,
    enrich: pd.DataFrame,
    concord: pd.DataFrame,
    selected: list[str],
) -> None:
    method_status = read_status()
    status_text = method_status.to_markdown(index=False) if not method_status.empty else "No method status table found."
    top_abund = (
        abundance[abundance["method"] == "Consensus"]
        .sort_values(["sample_id", "mean_proportion"], ascending=[True, False])
        .groupby("sample_id")
        .head(5)
    )
    top_coloc = (
        coloc[(coloc["group"] == "HS_lesional") & (coloc["score_name"] == "NIRG_core_score")]
        .sort_values("spearman_r", ascending=False)
        .groupby("sample_id")
        .head(5)
    )
    top_enrich = (
        enrich[(enrich["group"] == "HS_lesional") & (enrich["score_name"] == "NIRG_core_score")]
        .sort_values("delta_top_minus_rest", ascending=False)
        .groupby("sample_id")
        .head(5)
    )

    panel_note = """# Figure9B Panel Design Note

Figure9B upgrades the former spatial benchmark into formal spatial deconvolution.

| panel | purpose | data | boundary |
|---|---|---|---|
| A | Input and method gate | GSE175990 scRNA reference, GSE249729 spatial samples, RCTD/CARD status | Quality gate only |
| B | Cell-type abundance landscape | RCTD/CARD consensus mean proportions | Relative deconvolution abundance, not histologic truth |
| C | Method concordance | Spot-level RCTD versus CARD proportions | Agreement audit, not proof of accuracy |
| D | NIRG spatial score map | Previous Phase9 NIRG core score per spot | Spatial transcriptomic score only |
| E | Focus cell-type map | Consensus deconvolution proportion for the top co-localized cell type | Candidate spatial niche |
| F | Score-cell co-localization | Spearman correlations between cell proportion and NIRG scores | Association only |
| G | NIRG-high spot enrichment | Abundance difference in NIRG-high versus remaining spots | Candidate enrichment, not causality |
"""
    (REPORT_DIR / "Figure9B_panel_design_note.md").write_text(panel_note, encoding="utf-8")

    boundary = """# Figure9B Interpretation Boundary

Allowed wording:
- formal RCTD/CARD spatial deconvolution was completed for GSE249729.
- candidate cell-type spatial niches were estimated from a GSE175990 scRNA reference.
- NIRG-high spots showed candidate co-localization or enrichment patterns with deconvolved cell-type proportions.

Not allowed:
- causal cell type, true pathogenic niche, or real histology-confirmed cell identity.
- cell-type-specific NIRG mechanism proven by spatial data alone.
- diagnostic biomarker, therapeutic target, or drug efficacy conclusion.
- Schwann/glial spatial localization, because this rare reference population had too few cells for RCTD/CARD and was excluded from the formal deconvolution reference.

Main limitations:
- Only one spatial accession with two HS lesional samples and one normal sample was used.
- Deconvolution inherits reference annotation and platform biases from GSE175990.
- RCTD and CARD agreement supports robustness but does not replace experimental validation.
- Spot-level Visium-like data are mixtures and cannot prove single-cell spatial expression.
"""
    (REPORT_DIR / "Figure9B_interpretation_boundary.md").write_text(boundary, encoding="utf-8")

    report = f"""# Phase9B Formal Spatial Deconvolution Report

## Completion status
Completed.

## Objective
Upgrade Figure9 from a spatial benchmark to a formal spatial deconvolution layer for the HS neurogenic inflammation project.

## Inputs
- scRNA reference: GSE175990 annotated object.
- Spatial transcriptomics: GSE249729 HS1, HS2 and Normal1.
- Spatial scores: NIRG core, NIRG extended and ML candidate scores from Phase9 benchmark.
- Deconvolution methods: RCTD/spacexr and CARD.

## Method status
{status_text}

## Reference handling
The reference build initially contained 12 annotated populations. Schwann/glial cells had only 16 cells and were excluded from RCTD/CARD formal deconvolution because the method gate required at least 25 reference cells per cell type. The formal deconvolution therefore used 11 cell types.

## Top consensus cell-type abundance per sample
{top_abund[['sample_id','celltype','mean_proportion','median_proportion','spots_n']].to_markdown(index=False)}

## Top HS NIRG-core co-localization signals
{top_coloc[['sample_id','celltype','spearman_r','spearman_q','spots_n']].to_markdown(index=False)}

## Top HS NIRG-high spot enrichment signals
{top_enrich[['sample_id','celltype','delta_top_minus_rest','ratio_top_over_rest','top_spots_n','rest_spots_n']].to_markdown(index=False)}

## Selected Figure9B focus cell types
{', '.join(selected) if selected else 'No selected cell type'}

## Key outputs
- Source data: `{SOURCE_DIR}`
- Figures: `{FIG_DIR}`
- External source data copy: `{EXT_SOURCE_DIR}`
- External figure copy: `{EXT_FIG_DIR}`

## Claim boundary
This phase supports only candidate spatial co-localization and deconvolved cell-type niche prioritization. It does not prove causality, real knockout/overexpression effects, diagnostic biomarker readiness, drug target validity or therapeutic efficacy.
"""
    (REPORT_DIR / "phase9b_formal_deconvolution_report.md").write_text(report, encoding="utf-8")
    (REPORT_DIR / "phase9b_formal_deconvolution_copyable_report.md").write_text(report, encoding="utf-8")


def main() -> None:
    ensure_dirs()
    prop, spot, status = load_inputs()
    input_df = input_summary(status, spot)
    consensus, joined = build_consensus(prop, spot)
    abundance = summarize_abundance(consensus)
    concord = method_concordance(consensus)
    coloc = colocalization(joined)
    enrich = enrichment(joined)
    write_source_data(input_df, abundance, joined, coloc, enrich, concord)
    selected = selected_celltypes(coloc, abundance)
    make_main_figure(input_df, abundance, joined, coloc, enrich, concord)
    write_reports(input_df, abundance, coloc, enrich, concord, selected)
    print("Phase9B formal deconvolution assembly completed")
    print(f"source_data={SOURCE_DIR}")
    print(f"figures={FIG_DIR}")
    print(f"selected_celltypes={','.join(selected)}")


if __name__ == "__main__":
    main()
