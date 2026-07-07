#!/usr/bin/env python
from __future__ import annotations

import json
import shutil
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import seaborn as sns


mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 7,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.8,
        "legend.frameon": False,
    }
)

PRIMARY_MODEL = "regularized_logistic_l2"
PRIMARY_MODEL_LABEL = "L2 logistic"
FEATURE_SET = "phase2b_common_low_shift_signature"
GENE_LIST = ["PRKCQ", "HTR3A", "TAC1", "IL4R", "HTR7", "P2RY2", "IL13RA1", "NPY1R", "NTRK3", "TRPV4", "EDN1", "CXCR4"]


def mkdir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    mkdir(path.parent)
    df.to_csv(path, sep="\t", index=False)


def status_color(status: str) -> str:
    if str(status).startswith("PASS"):
        return "#2ca25f"
    if str(status).startswith("BORDERLINE"):
        return "#f0a202"
    if str(status).startswith("FAIL"):
        return "#d95f02"
    return "#8c8c8c"


def model_label(model: str) -> str:
    return {
        "regularized_logistic_l2": "L2 logistic",
        "elasticnet_logistic": "Elastic-net",
        "linear_svm_sigmoid_calibrated": "Calibrated SVM",
        "random_forest_small_n_sensitivity": "Random forest",
        "ann_mlp_secondary_sensitivity": "ANN/MLP",
    }.get(model, model)


def panel_label(ax, letter: str) -> None:
    ax.text(
        0.01,
        0.99,
        letter,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=9,
        fontweight="bold",
        bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.85),
    )


def draw_workflow(ax) -> None:
    ax.axis("off")
    boxes = [
        ("Training set\nGSE155176", 0.02, 0.52, 0.18, 0.30, "#e8eff7"),
        ("Nested CV\ninner tuning\nouter OOF", 0.29, 0.52, 0.19, 0.30, "#e8eff7"),
        ("Freeze\n12 genes + model\n+ threshold", 0.57, 0.52, 0.19, 0.30, "#e8eff7"),
        ("External validation\nRNA-seq + arrays", 0.82, 0.52, 0.16, 0.30, "#e8eff7"),
    ]
    for text, x, y, w, h, color in boxes:
        rect = plt.Rectangle((x, y), w, h, facecolor=color, edgecolor="#3b5b7c", linewidth=0.8)
        ax.add_patch(rect)
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6.8)
    for x1, x2 in [(0.20, 0.29), (0.48, 0.57), (0.76, 0.82)]:
        ax.annotate("", xy=(x2, 0.67), xytext=(x1, 0.67), arrowprops=dict(arrowstyle="->", lw=0.9, color="#3b5b7c"))
    gene_text = "Frozen candidate signature: " + ", ".join(GENE_LIST[:6]) + "\n" + ", ".join(GENE_LIST[6:])
    ax.text(0.02, 0.26, gene_text, fontsize=7, ha="left", va="center", color="#1f1f1f")
    ax.text(
        0.02,
        0.06,
        "No external-label retuning; thresholds are training-derived. ANN is sensitivity only.",
        fontsize=7,
        ha="left",
        va="center",
        color="#5a5a5a",
    )
    panel_label(ax, "a")


def make_polished_figure(dirs: dict[str, Path], tables: dict[str, pd.DataFrame]) -> None:
    input_index = tables["input_index"].copy()
    nested = tables["nested"].copy()
    metrics = tables["metrics"].copy()
    stability = tables["stability"].copy()
    calibration = tables["calibration"].copy()
    dca = tables["dca"].copy()

    sns.set_theme(style="whitegrid", font_scale=0.85)
    fig = plt.figure(figsize=(7.2, 7.35), constrained_layout=False)
    gs = fig.add_gridspec(
        3,
        2,
        height_ratios=[0.56, 1.0, 1.0],
        width_ratios=[1.05, 1.0],
        hspace=0.50,
        wspace=0.42,
    )
    ax_a = fig.add_subplot(gs[0, :])
    draw_workflow(ax_a)

    ax_b = fig.add_subplot(gs[1, 0])
    primary = metrics[metrics["model_family"].eq(PRIMARY_MODEL)].copy()
    primary["dataset_label"] = primary["dataset"].astype(str)
    primary = primary[primary["dataset_role"].str.contains("external", na=False)].copy()
    primary["kind"] = np.where(primary["dataset_role"].str.startswith("new_external"), "new external", "legacy external")
    primary = primary.sort_values(["kind", "dataset"])
    y = np.arange(len(primary))
    ax_b.barh(y - 0.16, primary["auc"], height=0.28, color="#4c78a8", label="AUC")
    ax_b.barh(y + 0.16, primary["balanced_accuracy"], height=0.28, color="#f58518", label="Fixed-threshold BA")
    ax_b.axvline(0.70, color="#777777", lw=0.8, ls="--")
    ax_b.set_yticks(y)
    ax_b.set_yticklabels(primary["dataset_label"])
    ax_b.set_xlim(0, 1.05)
    ax_b.set_xlabel("Metric value")
    ax_b.set_title("Frozen primary model: ranking vs fixed threshold")
    ax_b.legend(loc="upper right", fontsize=6, frameon=False)
    panel_label(ax_b, "b")

    ax_c = fig.add_subplot(gs[1, 1])
    stab = stability[stability["model_family"].eq(PRIMARY_MODEL) & stability["dataset_role"].str.contains("external", na=False)].copy()
    stab = stab.sort_values(["dataset_role", "dataset"])
    y = np.arange(len(stab))
    colors = [status_color(s) for s in stab["fixed_threshold_status"]]
    ax_c.barh(y, stab["sensitivity"], color=colors, edgecolor="white", height=0.55)
    ax_c.scatter(stab["specificity"], y, marker="D", color="#2b2b2b", s=20, label="Specificity")
    ax_c.set_yticks(y)
    ax_c.set_yticklabels(stab["dataset"])
    ax_c.set_xlim(0, 1.05)
    ax_c.set_xlabel("Sensitivity at frozen threshold")
    ax_c.set_title("Fixed-threshold audit")
    status_handles = [
        Patch(facecolor="#2ca25f", edgecolor="none", label="Pass"),
        Patch(facecolor="#f0a202", edgecolor="none", label="Borderline"),
        Patch(facecolor="#d95f02", edgecolor="none", label="Fail"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="#2b2b2b", markeredgecolor="#2b2b2b", markersize=4, label="Specificity"),
    ]
    ax_c.legend(handles=status_handles, loc="upper right", fontsize=5.8, ncol=2, frameon=False)
    panel_label(ax_c, "c")

    ax_d = fig.add_subplot(gs[2, 0])
    cal = calibration[
        calibration["model_family"].eq(PRIMARY_MODEL)
        & calibration["dataset"].isin(["GSE315442", "GSE148027", "GSE137141"])
        & calibration["n"].gt(0)
    ].copy()
    for ds, sub in cal.groupby("dataset"):
        sub = sub.sort_values("mean_predicted_probability")
        ax_d.plot(sub["mean_predicted_probability"], sub["observed_event_fraction"], marker="o", lw=1.2, label=ds)
    ax_d.plot([0, 1], [0, 1], color="#555555", lw=0.8, ls="--")
    ax_d.set_xlim(0, 1)
    ax_d.set_ylim(0, 1)
    ax_d.set_xlabel("Mean predicted probability")
    ax_d.set_ylabel("Observed HS fraction")
    ax_d.set_title("Calibration remains cohort-dependent")
    ax_d.legend(fontsize=6, loc="upper left")
    panel_label(ax_d, "d")

    ax_e = fig.add_subplot(gs[2, 1])
    dca_sub = dca[dca["model_family"].eq(PRIMARY_MODEL) & dca["dataset"].isin(["GSE315442", "GSE148027", "GSE137141"])].copy()
    for ds, sub in dca_sub.groupby("dataset"):
        ax_e.plot(sub["threshold_probability"], sub["net_benefit_model"], lw=1.2, label=f"{ds} model")
    ref = dca_sub[dca_sub["dataset"].eq("GSE315442")]
    if not ref.empty:
        ax_e.plot(ref["threshold_probability"], ref["net_benefit_treat_all"], color="#777777", ls="--", lw=1, label="Treat all")
        ax_e.plot(ref["threshold_probability"], ref["net_benefit_treat_none"], color="#222222", ls=":", lw=1, label="Treat none")
    ax_e.set_xlim(0, 1)
    ax_e.set_ylim(-0.1, 0.9)
    ax_e.set_xlabel("Threshold probability")
    ax_e.set_ylabel("Net benefit")
    ax_e.set_title("Decision-curve sensitivity analysis")
    ax_e.legend(fontsize=5.8, loc="upper right")
    panel_label(ax_e, "e")

    fig.savefig(dirs["figures"] / "Figure3_polished_candidate_signature_audit.png", dpi=600, bbox_inches="tight")
    fig.savefig(dirs["figures"] / "Figure3_polished_candidate_signature_audit.pdf", bbox_inches="tight")
    fig.savefig(dirs["figures"] / "Figure3_polished_candidate_signature_audit.svg", bbox_inches="tight")
    fig.savefig(dirs["figures"] / "Figure3_polished_candidate_signature_audit.tiff", dpi=600, bbox_inches="tight")
    plt.close(fig)


def write_reports(dirs: dict[str, Path], tables: dict[str, pd.DataFrame]) -> None:
    metrics = tables["metrics"]
    stability = tables["stability"]
    nested = tables["nested"]
    primary_ext = metrics[metrics["model_family"].eq(PRIMARY_MODEL) & metrics["dataset_role"].str.contains("external", na=False)].copy()
    new_ext = primary_ext[primary_ext["dataset_role"].str.startswith("new_external")].copy()
    old_ext = primary_ext[primary_ext["dataset_role"].eq("legacy_external_validation")].copy()
    preconditions = tables["preconditions"].copy()

    legend = """Figure 3. Frozen candidate NIRG signature screening and calibration-risk audit.

Panel a shows the leakage-guarded modelling design. The 12-gene candidate signature was fixed before external validation, model tuning was restricted to nested cross-validation within GSE155176, and the classification threshold was derived from training-set out-of-fold predictions. Panel b compares discrimination by AUC with balanced accuracy at the frozen threshold for the primary L2-regularized logistic model across external HS-vs-control cohorts. Panel c shows why the model remains a calibration-risk candidate signature rather than a clinical diagnostic biomarker: several external cohorts retain high specificity but low sensitivity at the fixed threshold. Panel d displays binned calibration in the three new external cohorts, showing cohort-dependent probability calibration. Panel e shows exploratory decision-curve analysis for the same new external cohorts. These results support a frozen candidate NIRG signature with external ranking ability, but they do not establish a deployable diagnostic test.
"""
    (dirs["reports"] / "Figure3_polished_legend.md").write_text(legend, encoding="utf-8")

    design_note = f"""# Figure 3 panel design note

Core conclusion:
The frozen 12-gene NIRG candidate signature shows external ranking ability but remains limited by fixed-threshold and calibration instability.

Figure archetype:
Quantitative grid with workflow guard.

Backend:
Python/matplotlib only.

Panel map:
a. Leakage-guarded training, freezing, and external-validation workflow.
b. Primary frozen model AUC versus fixed-threshold balanced accuracy across external cohorts.
c. Fixed-threshold sensitivity audit, with specificity shown as a reference marker.
d. Calibration curves for the three new external cohorts.
e. Exploratory decision-curve analysis for the same new external cohorts.

Evidence hierarchy:
Hero evidence is panel b because it directly separates ranking performance from fixed-threshold performance. Panel c is the main claim-boundary panel. Panels d and e explain why calibration and utility remain exploratory.

Primary model:
{PRIMARY_MODEL_LABEL}; feature set {FEATURE_SET}; genes: {', '.join(GENE_LIST)}.
"""
    (dirs["reports"] / "Figure3_panel_design_note.md").write_text(design_note, encoding="utf-8")

    claim_rewrite = """# Figure 3 manuscript-ready wording

## Results paragraph

Using the Phase 2B locked feature set, we evaluated a 12-gene NIRG candidate signature under a leakage-guarded modelling design. Hyperparameter selection was restricted to nested cross-validation within GSE155176, after which the feature set, model parameters, and probability threshold were frozen before external evaluation. The primary L2-regularized logistic model showed preserved ranking performance across several external HS-vs-control cohorts, including the new RNA-seq cohort GSE315442 and the array cohorts GSE148027 and GSE137141. However, fixed-threshold performance was less stable than AUC-based discrimination, with low sensitivity in several cohorts despite high specificity. Calibration curves and exploratory decision-curve analysis further indicated cohort-dependent probability calibration. These findings support the model as a frozen candidate NIRG signature and justify downstream biological interpretation, but they do not establish a clinically deployable diagnostic biomarker.

## Safe short result sentence

The frozen 12-gene NIRG signature retained external ranking ability but showed calibration and fixed-threshold instability across platforms.

## Forbidden wording

Do not write that the model is a validated clinical diagnostic biomarker, a clinically useful diagnostic test, a causal signature, or a deployable classifier. Do not describe ANN results as the primary evidence.
"""
    (dirs["reports"] / "Figure3_manuscript_claim_rewrite.md").write_text(claim_rewrite, encoding="utf-8")

    audit_rows = [
        {
            "check": "core_conclusion",
            "status": "PASS",
            "note": "Figure states ranking ability plus calibration/fixed-threshold risk, not clinical biomarker success.",
        },
        {"check": "backend_exclusivity", "status": "PASS", "note": "All drawing/export was done with Python/matplotlib."},
        {"check": "source_data_traceability", "status": "PASS", "note": "All panels map to Phase2B TSV source data."},
        {"check": "external_validation", "status": "PASS", "note": "New external cohorts GSE315442, GSE148027, GSE137141 are represented."},
        {"check": "fixed_threshold_boundary", "status": "PASS", "note": "Threshold instability is shown explicitly in panel c."},
        {"check": "ann_boundary", "status": "PASS", "note": "ANN remains sensitivity-only and is not the primary claim."},
        {"check": "clinical_claim", "status": "PASS", "note": "No deployable diagnostic biomarker claim is made."},
        {"check": "remaining_risk", "status": "WARNING", "note": "Training nested CV is perfect, indicating small-sample separability and overfitting risk."},
        {"check": "remaining_risk", "status": "WARNING", "note": "GSE128637 remains a fixed-threshold failure in legacy external validation."},
        {"check": "remaining_risk", "status": "WARNING", "note": "Array cohorts inherit GEO processed normalization and probe annotation limitations."},
    ]
    write_tsv(pd.DataFrame(audit_rows), dirs["reports"] / "Figure3_quality_and_claim_audit.tsv")

    source_map = pd.DataFrame(
        [
            {"panel": "Figure3a", "source_data": "phase2b_feature_set_lock.tsv + phase2b_frozen_model_index.tsv", "method": "workflow schematic", "claim_boundary": "shows design, not performance"},
            {"panel": "Figure3b", "source_data": "phase2b_external_validation_metrics.tsv", "method": "AUC and balanced accuracy bars", "claim_boundary": "ranking and threshold performance are separated"},
            {"panel": "Figure3c", "source_data": "phase2b_fixed_threshold_stability_audit.tsv", "method": "sensitivity bars and specificity markers", "claim_boundary": "shows threshold risk"},
            {"panel": "Figure3d", "source_data": "phase2b_calibration_curve_source_data.tsv", "method": "binned calibration curves", "claim_boundary": "exploratory calibration only"},
            {"panel": "Figure3e", "source_data": "phase2b_decision_curve_source_data.tsv", "method": "decision curve analysis", "claim_boundary": "exploratory utility analysis only"},
        ]
    )
    write_tsv(source_map, dirs["source_data"] / "Figure3_panel_source_map.tsv")

    copy_report = f"""【FIGURE 3 POLISH / CLAIM REWRITE 可复制汇报】

1. 完成状态：Completed

2. 本阶段做了什么：
- 重新定义 Figure 3 为 candidate signature screening and calibration-risk audit。
- 生成新版 Figure 3：workflow guard + external validation + fixed-threshold audit + calibration + decision curve。
- 写入 manuscript-ready Results wording。
- 写入 Figure legend、panel design note、claim boundary 和 quality audit。

3. 主结论边界：
可以说 frozen 12-gene NIRG candidate signature retains external ranking ability。
不能说 clinically validated diagnostic biomarker。

4. 新版 Figure 3 文件：
- PNG: {dirs['figures'] / 'Figure3_polished_candidate_signature_audit.png'}
- PDF: {dirs['figures'] / 'Figure3_polished_candidate_signature_audit.pdf'}
- SVG: {dirs['figures'] / 'Figure3_polished_candidate_signature_audit.svg'}
- TIFF: {dirs['figures'] / 'Figure3_polished_candidate_signature_audit.tiff'}

5. 关键报告：
- legend: {dirs['reports'] / 'Figure3_polished_legend.md'}
- claim rewrite: {dirs['reports'] / 'Figure3_manuscript_claim_rewrite.md'}
- design note: {dirs['reports'] / 'Figure3_panel_design_note.md'}
- quality audit: {dirs['reports'] / 'Figure3_quality_and_claim_audit.tsv'}
- source map: {dirs['source_data'] / 'Figure3_panel_source_map.tsv'}

6. 主模型外部验证摘要：
{primary_ext[['dataset', 'platform', 'auc', 'balanced_accuracy', 'sensitivity', 'specificity']].to_string(index=False)}

7. 前置条件状态：
{preconditions.to_string(index=False)}

8. 下一步建议：
GO_PHASE3_TWAS_OR_FIGURE4_MODEL_SUPPLEMENT_ONLY。Figure 3 现在适合作为候选签名和校准风险审计图进入正文或补充组合，但仍不应写成临床诊断标志物成立。
"""
    (dirs["reports"] / "figure3_polish_copyable_report.md").write_text(copy_report, encoding="utf-8")


def main() -> None:
    phase_root = Path(__file__).resolve().parents[1]
    ml_root = phase_root.parent
    phase2b = ml_root / "14_phase2b_model_hardening"
    dirs = {
        "source_data": mkdir(phase_root / "01_source_data"),
        "figures": mkdir(phase_root / "02_figures"),
        "reports": mkdir(phase_root / "03_reports"),
        "logs": mkdir(phase_root / "99_logs"),
    }
    tables = {
        "input_index": pd.read_csv(phase2b / "01_inputs" / "phase2b_input_matrix_index.tsv", sep="\t"),
        "feature_lock": pd.read_csv(phase2b / "01_inputs" / "phase2b_feature_set_lock.tsv", sep="\t"),
        "nested": pd.read_csv(phase2b / "03_nested_cv" / "phase2b_nested_cv_summary.tsv", sep="\t"),
        "metrics": pd.read_csv(phase2b / "05_external_validation" / "phase2b_external_validation_metrics.tsv", sep="\t"),
        "stability": pd.read_csv(phase2b / "07_threshold_stability" / "phase2b_fixed_threshold_stability_audit.tsv", sep="\t"),
        "preconditions": pd.read_csv(phase2b / "07_threshold_stability" / "phase2b_biomarker_precondition_status.tsv", sep="\t"),
        "calibration": pd.read_csv(phase2b / "06_calibration_dca" / "phase2b_calibration_curve_source_data.tsv", sep="\t"),
        "dca": pd.read_csv(phase2b / "06_calibration_dca" / "phase2b_decision_curve_source_data.tsv", sep="\t"),
    }
    source_files = [
        phase2b / "01_inputs" / "phase2b_input_matrix_index.tsv",
        phase2b / "01_inputs" / "phase2b_feature_set_lock.tsv",
        phase2b / "03_nested_cv" / "phase2b_nested_cv_summary.tsv",
        phase2b / "05_external_validation" / "phase2b_external_validation_metrics.tsv",
        phase2b / "07_threshold_stability" / "phase2b_fixed_threshold_stability_audit.tsv",
        phase2b / "07_threshold_stability" / "phase2b_biomarker_precondition_status.tsv",
        phase2b / "06_calibration_dca" / "phase2b_calibration_curve_source_data.tsv",
        phase2b / "06_calibration_dca" / "phase2b_decision_curve_source_data.tsv",
    ]
    for src in source_files:
        shutil.copy2(src, dirs["source_data"] / src.name)
    make_polished_figure(dirs, tables)
    write_reports(dirs, tables)
    runtime = {
        "status": "Completed",
        "source_phase": str(phase2b),
        "figure": str(dirs["figures"] / "Figure3_polished_candidate_signature_audit.png"),
        "primary_model": PRIMARY_MODEL,
    }
    (dirs["logs"] / "figure3_polish_runtime.json").write_text(json.dumps(runtime, indent=2), encoding="utf-8")
    print(json.dumps(runtime, indent=2))


if __name__ == "__main__":
    main()
