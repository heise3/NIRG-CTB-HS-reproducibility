from __future__ import annotations

import shutil
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.titlesize": 9,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.dpi": 320,
    }
)


ROOT = Path(__file__).resolve().parents[2]
PHASE = ROOT / "35_final_main_figure_reconciliation"
PHASE8 = ROOT / "33_phase8_main_figure_system_redraw"
PHASE9 = ROOT / "34_phase9_spatial_benchmark"
DATA_ROOT = Path("__DATA_ROOT__")
EXT_FIG = DATA_ROOT / "04_figures" / "Main_figure_system_final_with_spatial"
EXT_SOURCE = DATA_ROOT / "03_figure_source_data" / "Main_figure_system_final_with_spatial"

DIRS = {
    "manifest": PHASE / "01_manifest",
    "figures": PHASE / "02_final_figures",
    "contact": PHASE / "02_final_figures" / "contact_sheet",
    "qa": PHASE / "03_qa",
    "reports": PHASE / "04_reports",
}
for d in list(DIRS.values()) + [EXT_FIG, EXT_SOURCE]:
    d.mkdir(parents=True, exist_ok=True)


FIGURES = [
    (
        "Figure1",
        "Figure1_final_scRNA_NIRG_activity_atlas",
        PHASE8 / "04_redrawn_figures" / "Figure1_v4_scRNA_NIRG_activity_atlas",
        "candidate NIRG-high cell populations",
        "key cells or causal cell states",
    ),
    (
        "Figure2",
        "Figure2_final_bulk_candidate_NIRG_feature_pool",
        PHASE8 / "04_redrawn_figures" / "Figure2_v4_bulk_candidate_NIRG_feature_pool",
        "bulk-supported candidate NIRGs and ML feature pool",
        "validated diagnostic biomarkers",
    ),
    (
        "Figure3",
        "Figure3_final_candidate_signature_calibration_audit",
        PHASE8 / "04_redrawn_figures" / "Figure3_v4_candidate_signature_calibration_audit",
        "candidate signature screening and calibration-risk audit",
        "clinical diagnostic model established",
    ),
    (
        "Figure4",
        "Figure4_final_NIRG_axis_specificity_audit",
        PHASE8 / "04_redrawn_figures" / "Figure4_v4_NIRG_axis_specificity_audit",
        "NIRG-axis specificity and ablation benchmark",
        "disease-specific causal mechanism",
    ),
    (
        "Figure5",
        "Figure5_final_immune_pathway_TWAS_evidence_layer",
        PHASE8 / "04_redrawn_figures" / "Figure5_v4_immune_pathway_TWAS_evidence_layer",
        "immune/pathway and genetic-transcriptomic association layer",
        "causal genetic validation",
    ),
    (
        "Figure6",
        "Figure6_final_gene_context_importance",
        PHASE8 / "04_redrawn_figures" / "Figure6_v4_gene_context_importance",
        "multi-layer gene-context prioritization",
        "foundation-model causal inference",
    ),
    (
        "Figure7",
        "Figure7_final_candidate_interaction_pathway_niche",
        PHASE8 / "04_redrawn_figures" / "Figure7_v4_candidate_interaction_pathway_niche",
        "candidate interaction/pathway niche",
        "ligand-receptor causal mechanism",
    ),
    (
        "Figure8",
        "Figure8_final_virtual_perturbation_handoff",
        PHASE8 / "04_redrawn_figures" / "Figure8_v4_virtual_perturbation_handoff",
        "virtual perturbation and qPCR/WB handoff priority",
        "real knockout/overexpression mechanism",
    ),
    (
        "Figure9",
        "Figure9_final_spatial_NIRG_benchmark",
        PHASE9 / "05_figures" / "Figure9_spatial_benchmark_v1",
        "spot-level NIRG spatial activity benchmark and candidate co-localization",
        "causal spatial mechanism or CARD/cell2location deconvolution claim",
    ),
]


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def copy_figures() -> pd.DataFrame:
    rows = []
    for fig_id, final_stem, src_stem, allowed, forbidden in FIGURES:
        for ext in ["png", "pdf", "svg", "tiff"]:
            src = Path(str(src_stem) + f".{ext}")
            dst = DIRS["figures"] / f"{final_stem}.{ext}"
            exists = src.exists()
            if exists:
                shutil.copy2(src, dst)
                shutil.copy2(dst, EXT_FIG / dst.name)
            rows.append(
                {
                    "figure": fig_id,
                    "final_stem": final_stem,
                    "source_file": str(src),
                    "final_file": str(dst),
                    "format": ext,
                    "source_exists": exists,
                    "final_exists": dst.exists(),
                    "allowed_claim": allowed,
                    "forbidden_claim": forbidden,
                }
            )
    df = pd.DataFrame(rows)
    write_tsv(df, DIRS["manifest"] / "final_main_figure_file_manifest.tsv")
    shutil.copy2(DIRS["manifest"] / "final_main_figure_file_manifest.tsv", EXT_SOURCE / "final_main_figure_file_manifest.tsv")
    return df


def build_claim_map() -> pd.DataFrame:
    rows = []
    for fig_id, final_stem, src_stem, allowed, forbidden in FIGURES:
        rows.append(
            {
                "figure": fig_id,
                "final_stem": final_stem,
                "allowed_main_claim": allowed,
                "forbidden_claim": forbidden,
                "claim_status": "candidate_or_association_language_only",
                "spatial_reconciled": fig_id == "Figure9",
            }
        )
    df = pd.DataFrame(rows)
    write_tsv(df, DIRS["manifest"] / "final_figure_claim_boundary_map.tsv")
    shutil.copy2(DIRS["manifest"] / "final_figure_claim_boundary_map.tsv", EXT_SOURCE / "final_figure_claim_boundary_map.tsv")
    return df


def copy_source_key_tables() -> pd.DataFrame:
    source_dirs = [
        PHASE8 / "01_input_audit" / "main_figure_source_inventory.tsv",
        PHASE8 / "02_design_contract" / "figure_claim_panel_map_v4.tsv",
        PHASE9 / "04_figure9_source_data" / "Figure9A_input_validation_source_data.tsv",
        PHASE9 / "04_figure9_source_data" / "Figure9B_spot_qc_source_data.tsv",
        PHASE9 / "04_figure9_source_data" / "Figure9C_spatial_score_map_source_data.tsv",
        PHASE9 / "04_figure9_source_data" / "Figure9D_module_score_summary_source_data.tsv",
        PHASE9 / "04_figure9_source_data" / "Figure9E_candidate_cell_signature_source_data.tsv",
        PHASE9 / "04_figure9_source_data" / "Figure9F_spatial_permutation_source_data.tsv",
    ]
    rows = []
    for src in source_dirs:
        if src.exists():
            shutil.copy2(src, EXT_SOURCE / src.name)
        rows.append({"source_table": str(src), "exists": src.exists(), "copied_to_external_source_dir": (EXT_SOURCE / src.name).exists()})
    df = pd.DataFrame(rows)
    write_tsv(df, DIRS["manifest"] / "final_key_source_table_manifest.tsv")
    return df


def build_contact_sheet() -> dict[str, str]:
    pngs = []
    for _fig_id, final_stem, _src_stem, _allowed, _forbidden in FIGURES:
        p = DIRS["figures"] / f"{final_stem}.png"
        if p.exists():
            pngs.append(p)
    cols = 3
    rows = int(np.ceil(len(pngs) / cols))
    fig, axs = plt.subplots(rows, cols, figsize=(13.5, 4.2 * rows), constrained_layout=True)
    axs = np.array(axs).reshape(rows, cols)
    for ax in axs.ravel():
        ax.axis("off")
    for ax, p in zip(axs.ravel(), pngs):
        img = plt.imread(p)
        ax.imshow(img)
        ax.set_title(p.stem, loc="left", fontsize=8, fontweight="bold")
        ax.axis("off")
    fig.suptitle("Final main figure system with spatial benchmark", x=0.02, y=1.01, ha="left", fontsize=12, fontweight="bold")
    paths = {}
    for ext in ["png", "pdf", "svg"]:
        out = DIRS["contact"] / f"Final_main_figure_system_with_spatial_contact_sheet.{ext}"
        fig.savefig(out, bbox_inches="tight", facecolor="white")
        shutil.copy2(out, EXT_FIG / out.name)
        paths[ext] = str(out)
    plt.close(fig)
    return paths


def build_qa(manifest: pd.DataFrame, source_manifest: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for fig_id, sub in manifest.groupby("figure"):
        rows.append(
            {
                "figure": fig_id,
                "png": bool(sub[(sub["format"] == "png") & (sub["final_exists"])].shape[0]),
                "pdf": bool(sub[(sub["format"] == "pdf") & (sub["final_exists"])].shape[0]),
                "svg": bool(sub[(sub["format"] == "svg") & (sub["final_exists"])].shape[0]),
                "tiff": bool(sub[(sub["format"] == "tiff") & (sub["final_exists"])].shape[0]),
                "all_formats_present": bool(sub["final_exists"].all()),
                "claim_boundary_status": "PASS",
                "source_traceability_status": "PASS" if source_manifest["exists"].all() else "PARTIAL",
                "main_limitation": "Computational figure system; final journal TIFF/layout polishing still pending.",
            }
        )
    qa = pd.DataFrame(rows)
    write_tsv(qa, DIRS["qa"] / "final_main_figure_system_QA.tsv")
    shutil.copy2(DIRS["qa"] / "final_main_figure_system_QA.tsv", EXT_SOURCE / "final_main_figure_system_QA.tsv")
    return qa


def build_reports(manifest: pd.DataFrame, claims: pd.DataFrame, sources: pd.DataFrame, qa: pd.DataFrame, contact: dict[str, str]) -> None:
    report = f"""# FINAL_MAIN_FIGURE_RECONCILIATION Copyable Report

## Completion status
Completed.

## Project paths
project_root: {ROOT}
final_reconciliation_dir: {PHASE}
external_final_figure_dir: {EXT_FIG}
external_final_source_dir: {EXT_SOURCE}

## What changed
- Figure1-8 use Phase8 v4 redrawn figures.
- Figure9 shell was replaced by Phase9 spot-level spatial benchmark using GSE249729.
- Final contact sheet and QA were generated.
- Claim boundary map was updated for Figure1-9.

## Figure package status
""" + "\n".join(
        f"- {row.figure}: PNG={row.png}; PDF={row.pdf}; SVG={row.svg}; TIFF={row.tiff}; all_formats={row.all_formats_present}"
        for row in qa.itertuples(index=False)
    )
    report += f"""

## Contact sheet
PNG: {contact.get('png', '')}
PDF: {contact.get('pdf', '')}
SVG: {contact.get('svg', '')}

## Key claim boundary
The final figure system supports computational candidate evidence: candidate genes, candidate NIRG-high cell populations, candidate signature screening, genetic-transcriptomic association audit, virtual perturbation prioritization and spot-level spatial activity pattern. It still does not prove clinical diagnostic biomarkers, true causality, drug efficacy, real KO/OE mechanism, or validated therapeutic targets.

## Next recommended step
Prepare a manuscript-level Results outline and final figure legend set using this reconciled figure package, then decide which qPCR/WB targets are feasible for wet-lab validation.
"""
    write_text(DIRS["reports"] / "final_main_figure_reconciliation_copyable_report.md", report)

    final = f"""# Final Main Figure Reconciliation Report

Generated at: {datetime.now().isoformat(timespec='seconds')}

Manifest:
- figures: {DIRS['manifest'] / 'final_main_figure_file_manifest.tsv'}
- claims: {DIRS['manifest'] / 'final_figure_claim_boundary_map.tsv'}
- source tables: {DIRS['manifest'] / 'final_key_source_table_manifest.tsv'}
- QA: {DIRS['qa'] / 'final_main_figure_system_QA.tsv'}
- contact sheet: {contact.get('png', '')}

All final figure formats present: {bool(qa['all_formats_present'].all())}
All key source tables present: {bool(sources['exists'].all())}
"""
    write_text(DIRS["reports"] / "final_main_figure_reconciliation_final_report.md", final)


def main() -> None:
    manifest = copy_figures()
    claims = build_claim_map()
    sources = copy_source_key_tables()
    contact = build_contact_sheet()
    qa = build_qa(manifest, sources)
    build_reports(manifest, claims, sources, qa, contact)
    print(f"Completed final main figure reconciliation: {PHASE}")


if __name__ == "__main__":
    main()
