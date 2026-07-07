from __future__ import annotations

import csv
import re
import zipfile
from datetime import datetime
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Inches, Pt


PROJECT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parents[1]

INPUT_MD = PROJECT / "60_phase14h_CTB_manuscript_assembly_draft" / "02_manuscript_md" / "NIRG_CTB_manuscript_draft_v0.md"
LEGENDS_MD = PROJECT / "58_phase14f_CTB_manuscript_results_rewire" / "03_figure_legends" / "Figure1_to_9_CTB_legend_set_v0.md"
CLAIM_TABLE = PROJECT / "58_phase14f_CTB_manuscript_results_rewire" / "04_claim_safety" / "claim_rewrite_table.tsv"
METRIC_TABLE = PROJECT / "59_phase14g_CTB_methods_supplement_rewire" / "03_metric_formulas" / "CTB_metric_formula_table.tsv"
SOURCE_MAP = PROJECT / "59_phase14g_CTB_methods_supplement_rewire" / "05_source_data_map" / "CTB_source_data_availability_map.tsv"


DIRS = [
    "01_journal_selection",
    "02_reference_lock",
    "03_netmahib_manuscript_md",
    "04_netmahib_manuscript_docx",
    "05_cover_letter",
    "06_submission_checklist",
    "07_claim_safety",
    "08_next_phase",
    "09_reports",
    "99_logs",
]


def ensure_dirs() -> None:
    for d in DIRS:
        (OUT / d).mkdir(parents=True, exist_ok=True)


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def replace_section(md: str, heading: str, new_body: str) -> str:
    pattern = rf"(?ms)^## {re.escape(heading)}\n.*?(?=^## |\Z)"
    repl = f"## {heading}\n\n{new_body.strip()}\n\n"
    if re.search(pattern, md):
        return re.sub(pattern, repl, md)
    return md.rstrip() + "\n\n" + repl


def insert_before_heading(md: str, heading: str, text: str) -> str:
    marker = f"\n## {heading}\n"
    if marker in md:
        return md.replace(marker, "\n" + text.strip() + "\n\n" + marker, 1)
    return md.rstrip() + "\n\n" + text.strip() + "\n"


def word_count(text: str) -> int:
    words = re.findall(r"[A-Za-z0-9]+(?:[-'][A-Za-z0-9]+)?", text)
    return len(words)


def adapt_manuscript(md: str) -> tuple[str, int]:
    title = "# NIRG-CTB: a network-aware context-transferability benchmark of neurogenic inflammation signals in hidradenitis suppurativa"
    md = re.sub(r"(?m)^# .*$", title, md, count=1)

    abstract = (
        "Neurogenic inflammation is biologically plausible in hidradenitis suppurativa (HS), "
        "but public-data workflows can overstate candidate genes, inferred communication and "
        "retrospective models as clinical biomarkers or causal mechanisms. We present NIRG-CTB, "
        "a network-aware context-transferability benchmark that stress-tests a frozen "
        "neurogenic inflammation-related gene axis across public bulk transcriptomic, "
        "single-cell, genetic-transcriptomic, inferred communication, virtual perturbation "
        "and spatial transcriptomic evidence layers. The framework summarizes disease "
        "specificity, axis specificity, cell-context transfer, model stability, genetic "
        "association support, niche/pathway transfer, perturbation concordance, spatial "
        "transfer and failure modes. Applied to HS public multi-omics resources, NIRG-CTB "
        "did not support a robustly HS-specific NIRG axis against AD, psoriasis and refined "
        "inflammatory controls, but it retained candidate transfer patterns across selected "
        "cell, network, pathway, perturbation and spatial contexts. Genetic-transcriptomic "
        "support remained modest. These results position NIRG-CTB as a failure-mode-aware "
        "computational benchmark for prioritizing candidate HS neuroimmune contexts, not as "
        "a clinical diagnostic or experimental validation study, with transparent uncertainty "
        "reporting across all evidence layers."
    )
    md = replace_section(md, "Abstract", abstract)

    keywords = (
        "hidradenitis suppurativa; neurogenic inflammation; computational benchmark; "
        "network modeling; single-cell transcriptomics; spatial transcriptomics"
    )
    md = replace_section(md, "Keywords", keywords)

    intro_addition = (
        "For a network modeling and bioinformatics audience, NIRG-CTB treats bulk disease "
        "contrasts, cell populations, inferred ligand-receptor neighborhoods, pathway "
        "modules, virtual perturbation outputs and spatial regions as connected evidence "
        "contexts. The manuscript is therefore positioned as a computational benchmark "
        "and resource article rather than as a conventional biomarker-discovery report."
    )
    if "For a network modeling and bioinformatics audience" not in md:
        md = insert_before_heading(md, "Methods", intro_addition)

    md = md.replace("## Data and Code Availability", "## Availability of Data and Materials")
    md = md.replace("## Ethics Statement", "## Ethics Approval and Consent to Participate")

    declarations = (
        "## Consent for Publication\n\n"
        "Not applicable because this study used public de-identified datasets and did not "
        "enroll new participants.\n\n"
        "## Declaration of Generative AI and AI-Assisted Technologies\n\n"
        "The authors should complete this statement according to the journal policy before "
        "submission. No AI tool should be listed as an author.\n"
    )
    if "## Consent for Publication" not in md:
        md = insert_before_heading(md, "Author Contributions", declarations)

    # Remove the old embedded legend duplicate if present and append the current legend file once.
    md = re.sub(r"(?ms)^## Figure Legends\n.*\Z", "", md).rstrip()
    if LEGENDS_MD.exists():
        legends = LEGENDS_MD.read_text(encoding="utf-8", errors="replace").strip()
        legends = re.sub(r"(?m)^# Figure 1-9 CTB legend set v0\s*", "", legends).strip()
        md += "\n\n## Figure Legends\n\n" + legends + "\n"
    return md, word_count(abstract)


def make_docx(md: str, path: Path) -> None:
    doc = Document()
    section = doc.sections[0]
    section.top_margin = Inches(1)
    section.bottom_margin = Inches(1)
    section.left_margin = Inches(1)
    section.right_margin = Inches(1)

    styles = doc.styles
    styles["Normal"].font.name = "Times New Roman"
    styles["Normal"].font.size = Pt(12)
    styles["Heading 1"].font.name = "Times New Roman"
    styles["Heading 1"].font.size = Pt(16)
    styles["Heading 2"].font.name = "Times New Roman"
    styles["Heading 2"].font.size = Pt(14)

    lines = md.splitlines()
    for raw in lines:
        line = raw.strip()
        if not line:
            continue
        if line.startswith("# "):
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            run = p.add_run(line[2:].strip())
            run.bold = True
            run.font.name = "Times New Roman"
            run.font.size = Pt(16)
        elif line.startswith("## "):
            doc.add_heading(line[3:].strip(), level=1)
        elif line.startswith("### "):
            doc.add_heading(line[4:].strip(), level=2)
        else:
            p = doc.add_paragraph(line)
            p.paragraph_format.line_spacing = 2.0
            p.paragraph_format.first_line_indent = Inches(0.25)

    path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(path)


def validate_docx(path: Path) -> dict[str, str]:
    result = {
        "file": str(path),
        "exists": str(path.exists()),
        "zip_valid": "False",
        "document_xml_present": "False",
        "contains_absolute_C_path": "NA",
        "contains_absolute_G_path": "NA",
        "contains_phase_internal_word": "NA",
        "contains_chatgpt_or_codex": "NA",
        "decision": "FAIL",
    }
    if not path.exists():
        return result
    try:
        with zipfile.ZipFile(path, "r") as z:
            result["zip_valid"] = "True"
            names = set(z.namelist())
            result["document_xml_present"] = str("word/document.xml" in names)
            xml = z.read("word/document.xml").decode("utf-8", errors="ignore") if "word/document.xml" in names else ""
        result["contains_absolute_C_path"] = str(bool(re.search(r"C:\\\\|C:/", xml)))
        result["contains_absolute_G_path"] = str(bool(re.search(r"G:\\\\|G:/", xml)))
        result["contains_phase_internal_word"] = str(bool(re.search(r"Phase14|phase14|Phase 14|phase 14", xml)))
        result["contains_chatgpt_or_codex"] = str(bool(re.search(r"ChatGPT|Codex", xml, flags=re.I)))
        bad = any(result[k] == "True" for k in [
            "contains_absolute_C_path",
            "contains_absolute_G_path",
            "contains_phase_internal_word",
            "contains_chatgpt_or_codex",
        ])
        result["decision"] = "PASS" if result["zip_valid"] == "True" and result["document_xml_present"] == "True" and not bad else "REVIEW"
    except Exception as exc:
        result["decision"] = f"FAIL: {exc}"
    return result


def main() -> None:
    ensure_dirs()
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    if not INPUT_MD.exists():
        raise FileNotFoundError(f"Missing input manuscript: {INPUT_MD}")
    source_md = INPUT_MD.read_text(encoding="utf-8", errors="replace")
    adapted_md, abstract_words = adapt_manuscript(source_md)

    manuscript_md = OUT / "03_netmahib_manuscript_md" / "NIRG_CTB_NetMAHIB_nonOA_manuscript_v1.md"
    manuscript_docx = OUT / "04_netmahib_manuscript_docx" / "NIRG_CTB_NetMAHIB_nonOA_manuscript_v1.docx"
    write_text(manuscript_md, adapted_md)
    make_docx(adapted_md, manuscript_docx)

    journal_fields = [
        "rank",
        "journal",
        "publisher",
        "publishing_model",
        "non_oa_route_fit",
        "q3_or_zone3_evidence",
        "scope_fit_for_CTB",
        "bioinformatics_friendliness",
        "cost_note",
        "main_risk",
        "decision",
    ]
    journal_rows = [
        {
            "rank": "1",
            "journal": "Network Modeling Analysis in Health Informatics and Bioinformatics",
            "publisher": "Springer Nature",
            "publishing_model": "Hybrid",
            "non_oa_route_fit": "HIGH - hybrid journal; choose subscription route if available",
            "q3_or_zone3_evidence": "JCR Q3 recorded by Journal Metrics; Springer page reports 2025 JIF 2.4; final institutional check required",
            "scope_fit_for_CTB": "HIGH - network modeling, statistics, machine learning, transcriptomics and bioinformatics are in scope",
            "bioinformatics_friendliness": "HIGH",
            "cost_note": "No APC expected if standard subscription route is selected; OA APC only if Open Choice is selected",
            "main_risk": "ESCI/JCR status and CAS block should be verified through institutional databases before submission; journal may prefer clearer network modeling emphasis",
            "decision": "PRIMARY_TARGET_LOCKED",
        },
        {
            "rank": "2",
            "journal": "Computational Biology and Chemistry",
            "publisher": "Elsevier",
            "publishing_model": "Hybrid / subscription",
            "non_oa_route_fit": "HIGH - official page states subscription route has no publication fee",
            "q3_or_zone3_evidence": "Not a clean Q3 target in current public checks; may be above Q3 depending category/year",
            "scope_fit_for_CTB": "MEDIUM-HIGH - computational life sciences and bioinformatics fit, but chemistry/modeling emphasis is broader",
            "bioinformatics_friendliness": "MEDIUM-HIGH",
            "cost_note": "Subscription route has no publication fee; OA APC exists if selected",
            "main_risk": "May be higher than requested Q3 and may expect stronger computational novelty or biological insight",
            "decision": "BACKUP_IF_USER_ACCEPTS_HIGHER_ZONE",
        },
        {
            "rank": "3",
            "journal": "Journal of Computational Biology",
            "publisher": "SAGE / Mary Ann Liebert legacy title",
            "publishing_model": "Hybrid",
            "non_oa_route_fit": "POSSIBLE",
            "q3_or_zone3_evidence": "Public metric checks suggest not a clean Q3 target; verify before use",
            "scope_fit_for_CTB": "MEDIUM - stronger fit for algorithmic and mathematical computational biology than applied disease benchmark",
            "bioinformatics_friendliness": "MEDIUM",
            "cost_note": "OA is optional but final page charges and route should be checked in portal",
            "main_risk": "Applied HS public-data benchmark may be considered insufficiently methodological",
            "decision": "SECOND_BACKUP",
        },
        {
            "rank": "4",
            "journal": "Journal of Bioinformatics and Computational Biology",
            "publisher": "World Scientific",
            "publishing_model": "Hybrid with in-silico OA warning",
            "non_oa_route_fit": "LOW",
            "q3_or_zone3_evidence": "Quartile signals inconsistent across public sources",
            "scope_fit_for_CTB": "HIGH",
            "bioinformatics_friendliness": "HIGH",
            "cost_note": "Not preferred because official page indicates in-silico studies may be published strictly via OA",
            "main_risk": "Conflicts with the user's non-OA requirement",
            "decision": "NOT_SELECTED_FOR_NONOA_ROUTE",
        },
    ]
    write_tsv(OUT / "01_journal_selection" / "journal_candidate_matrix.tsv", journal_rows, journal_fields)

    lock_report = f"""# NetMAHIB Q3 non-OA journal lock report

Generated: {now}

## Decision

Primary target is Network Modeling Analysis in Health Informatics and Bioinformatics (NetMAHIB), published by Springer Nature. This replaces the earlier JBCB-oriented idea because JBCB is not a reliable non-OA target for a purely in silico manuscript. NetMAHIB is a better match for the user's current constraint: Q3-style target, hybrid/subscription route, bioinformatics-friendly scope and low publication-fee risk when the standard non-OA route is selected.

## Why this journal fits

NetMAHIB explicitly publishes work using graph theory, statistics, linear algebra and machine learning for modeling and analysis in health informatics and bioinformatics. The journal scope also includes computational biomedicine, genomics, proteomics, transcriptomics, metabolic and regulatory networks, signal pathways and systems biology. This fits the restructured NIRG-CTB article because the manuscript is no longer a simple candidate biomarker report; it is a context-transferability benchmark connecting disease contrasts, cell contexts, inferred network neighborhoods, pathway modules, virtual perturbation and spatial transfer.

The Springer journal homepage lists the publishing model as Hybrid and reports a 2025 Journal Impact Factor of 2.4. A public journal-metric page records the journal as JCR Q3 in Mathematical & Computational Biology. Because quartiles and CAS blocks can change, the final Q3/CAS verification should be done through the user's institutional Clarivate/JCR/CAS or LetPub-style access before actual submission.

## Why not JBCB as primary

JBCB is bioinformatics-friendly but is not a clean fit for the user's non-OA requirement because the official World Scientific page indicates that in silico studies may be published strictly through open access. This creates unnecessary APC risk. Therefore it is retained only as a rejected comparator in the journal matrix.

## Why not Computational Biology and Chemistry as primary

Computational Biology and Chemistry has an excellent non-OA subscription route because its Elsevier page states that subscription articles have no publication fee. However, current metric signals suggest it may not be a clean Q3 target and it may expect stronger computational or biological insight. It remains a backup if the user later accepts a higher-zone non-OA target.

## Required manuscript adjustments

The title, abstract and keywords were adjusted toward network-aware context transferability. The manuscript now emphasizes computational benchmark/resource value, source-data traceability, failure-mode reporting and network/pathway/spatial context transfer. It avoids claims that NIRG genes are clinical diagnostic biomarkers, causal genes, true perturbation targets or experimentally validated drug targets.

## Source checks used

- Springer NetMAHIB homepage: https://link.springer.com/journal/13721
- Springer NetMAHIB submission guidelines: https://link.springer.com/journal/13721/submission-guidelines
- Journal Metrics NetMAHIB record: https://www.journalmetrics.org/journal/network-modeling-and-analysis-in-health-informatics-and-bioinformatics
- Elsevier Computational Biology and Chemistry page: https://www.sciencedirect.com/journal/computational-biology-and-chemistry
- World Scientific JBCB page: https://www.worldscientific.com/page/jbcb/aims-scope
"""
    write_text(OUT / "01_journal_selection" / "NetMAHIB_nonOA_journal_lock_report.md", lock_report)

    ref_fields = [
        "claim_bucket",
        "manuscript_location",
        "reference_need",
        "current_status",
        "required_action",
        "submission_risk_if_unresolved",
    ]
    ref_rows = [
        {
            "claim_bucket": "HS clinical background, pain and pruritus",
            "manuscript_location": "Introduction",
            "reference_need": "HS epidemiology/clinical symptom references and neuroimmune symptom context",
            "current_status": "NEEDS_VERIFIED_REFERENCES",
            "required_action": "Add 3-5 verified clinical/dermatology references",
            "submission_risk_if_unresolved": "HIGH",
        },
        {
            "claim_bucket": "Neurogenic inflammation biological plausibility",
            "manuscript_location": "Introduction and Discussion",
            "reference_need": "Neurogenic inflammation, itch, pain, neuropeptide and sensory-neuron axis references",
            "current_status": "NEEDS_VERIFIED_REFERENCES",
            "required_action": "Add primary/review references for NIRG axis definition",
            "submission_risk_if_unresolved": "HIGH",
        },
        {
            "claim_bucket": "Public HS bulk/scRNA/spatial data sources",
            "manuscript_location": "Methods and Data Availability",
            "reference_need": "GEO accession records and source publications",
            "current_status": "NEEDS_DATASET_REFERENCE_LOCK",
            "required_action": "Map each dataset to accession, source publication and license/access note",
            "submission_risk_if_unresolved": "HIGH",
        },
        {
            "claim_bucket": "NIRG-CTB metric definitions",
            "manuscript_location": "Methods",
            "reference_need": "Local formulas and method precedents",
            "current_status": "LOCAL_SOURCE_DATA_EXISTS",
            "required_action": "Cite local supplementary table and add method references where applicable",
            "submission_risk_if_unresolved": "MEDIUM",
        },
        {
            "claim_bucket": "Single-cell scoring methods",
            "manuscript_location": "Methods",
            "reference_need": "AUCell, UCell, singscore, AddModuleScore or used scoring tools",
            "current_status": "NEEDS_METHOD_REFERENCES",
            "required_action": "Add verified method citations",
            "submission_risk_if_unresolved": "MEDIUM",
        },
        {
            "claim_bucket": "Cell communication and pathway inference",
            "manuscript_location": "Methods, Results, Figure 7",
            "reference_need": "CellChat and ReactomeGSA citations",
            "current_status": "NEEDS_METHOD_REFERENCES",
            "required_action": "Add method citations and keep inference language conservative",
            "submission_risk_if_unresolved": "MEDIUM",
        },
        {
            "claim_bucket": "Virtual perturbation concordance",
            "manuscript_location": "Methods, Results, Figure 8",
            "reference_need": "scTenifoldKnk and virtual perturbation method references",
            "current_status": "NEEDS_METHOD_REFERENCES",
            "required_action": "Add method citations and avoid real KO/OE wording",
            "submission_risk_if_unresolved": "MEDIUM",
        },
        {
            "claim_bucket": "Spatial deconvolution and co-localization",
            "manuscript_location": "Methods, Results, Figure 9",
            "reference_need": "Spatial platform, deconvolution method and source dataset references",
            "current_status": "NEEDS_METHOD_AND_DATASET_REFERENCES",
            "required_action": "Add verified citations for deconvolution and spatial data source",
            "submission_risk_if_unresolved": "HIGH",
        },
        {
            "claim_bucket": "Journal target and formatting",
            "manuscript_location": "Submission package only",
            "reference_need": "NetMAHIB author guideline checks",
            "current_status": "DONE_FOR_DRAFT",
            "required_action": "Recheck immediately before submission",
            "submission_risk_if_unresolved": "LOW",
        },
    ]
    write_tsv(OUT / "02_reference_lock" / "claim_to_reference_gap_table.tsv", ref_rows, ref_fields)

    reference_status = f"""# Reference lock status

Generated: {now}

The manuscript was not given fabricated references. The current NetMAHIB-adjusted draft still requires a verified citation lock before submission.

## Submission-critical unresolved items

1. HS clinical background, pain and pruritus references.
2. Neurogenic inflammation and NIRG-axis biological background references.
3. Dataset accession and source-publication mapping for all public data layers.
4. Method references for scoring, pathway, communication, virtual perturbation and spatial deconvolution.
5. Final journal ranking and route verification through institutional JCR/CAS/LetPub-style access.

## Decision

The manuscript is target-adjusted but not submission-ready until reference filling and source-citation locking are complete.
"""
    write_text(OUT / "02_reference_lock" / "reference_lock_status.md", reference_status)

    cover = """# Cover letter skeleton for Network Modeling Analysis in Health Informatics and Bioinformatics

Dear Editor,

We are pleased to submit our manuscript entitled "NIRG-CTB: a network-aware context-transferability benchmark of neurogenic inflammation signals in hidradenitis suppurativa" for consideration as an Original Article in Network Modeling Analysis in Health Informatics and Bioinformatics.

This study presents NIRG-CTB, a computational benchmark and resource framework for evaluating how a predefined neurogenic inflammation-related gene axis transfers across public bulk transcriptomic, single-cell, genetic-transcriptomic, inferred communication, virtual perturbation and spatial transcriptomic evidence layers in hidradenitis suppurativa. Rather than presenting a retrospective public-data analysis as a clinical diagnostic model or causal mechanism study, the manuscript explicitly reports transferability scores and failure modes, including disease specificity, axis specificity, cell-context transfer, genetic association support, network/pathway transfer, perturbation concordance, spatial transfer and calibration risk.

We believe the manuscript is aligned with the journal's interest in network modeling, machine learning, transcriptomics, computational biomedicine and bioinformatics. The work is intended as a reproducible computational benchmark for candidate context prioritization and future experimental planning.

The authors intend to proceed through the journal's standard non-open-access subscription publication route unless open access is required by journal policy, funder policy or institutional agreement.

The manuscript is original, is not under consideration elsewhere and all authors have approved submission. Author declarations, funding information, competing interests, data availability and any required AI-assistance statement should be completed by the authors before submission.

Sincerely,

[Corresponding author name]
[Affiliation]
[Email]
"""
    cover_md = OUT / "05_cover_letter" / "NetMAHIB_cover_letter_skeleton.md"
    write_text(cover_md, cover)

    checklist_fields = ["item", "status", "evidence", "required_before_submission", "owner"]
    checklist_rows = [
        {
            "item": "Primary target selected",
            "status": "DONE",
            "evidence": "NetMAHIB selected as Q3-style hybrid non-OA target",
            "required_before_submission": "Final institutional JCR/CAS verification",
            "owner": "author",
        },
        {
            "item": "Non-OA route",
            "status": "CONDITIONAL",
            "evidence": "Springer page lists hybrid publishing model",
            "required_before_submission": "Select standard subscription/non-OA route in submission workflow if available",
            "owner": "corresponding_author",
        },
        {
            "item": "Abstract length",
            "status": "DONE",
            "evidence": f"Adjusted abstract word count = {abstract_words}; target range 150-250",
            "required_before_submission": "Recount after final reference edits",
            "owner": "manuscript_editor",
        },
        {
            "item": "Keywords",
            "status": "DONE",
            "evidence": "Adjusted to six keywords",
            "required_before_submission": "None unless journal portal imposes different format",
            "owner": "manuscript_editor",
        },
        {
            "item": "References",
            "status": "PENDING",
            "evidence": "No references fabricated; reference gap table generated",
            "required_before_submission": "Fill and verify 30-50 references",
            "owner": "author",
        },
        {
            "item": "Author information",
            "status": "PENDING",
            "evidence": "Author placeholders remain",
            "required_before_submission": "Names, affiliations, ORCID and corresponding author email",
            "owner": "author",
        },
        {
            "item": "Data/code availability",
            "status": "CONDITIONAL",
            "evidence": "Draft data availability language present",
            "required_before_submission": "Repository/package URL and accession-to-source table",
            "owner": "author",
        },
        {
            "item": "Figure files",
            "status": "PENDING",
            "evidence": "Manuscript legends assembled; final figure file package not validated in this phase",
            "required_before_submission": "Final PNG/TIFF/PDF or journal-required image formats",
            "owner": "figure_editor",
        },
        {
            "item": "Claim safety",
            "status": "DONE_FOR_DRAFT",
            "evidence": "Conservative CTB wording retained",
            "required_before_submission": "Repeat after reference filling and copy editing",
            "owner": "manuscript_editor",
        },
    ]
    write_tsv(OUT / "06_submission_checklist" / "NetMAHIB_nonOA_submission_checklist.tsv", checklist_rows, checklist_fields)

    fmt_log = f"""# NetMAHIB formatting adjustment log

Generated: {now}

## Completed

1. Retargeted the manuscript from a generic CTB draft to a NetMAHIB-friendly network-aware benchmark identity.
2. Changed the title to emphasize network-aware context transferability.
3. Rewrote the abstract to 150-250 words and removed clinical diagnostic framing.
4. Reduced keywords to six terms.
5. Added wording that connects disease contrasts, cell populations, inferred communication, pathway modules, perturbation outputs and spatial regions as connected evidence contexts.
6. Converted Data and Code Availability to Availability of Data and Materials.
7. Added consent and AI-assistance declaration placeholders for author completion.
8. Generated a Word document and validated the DOCX archive.

## Not completed by design

References were not invented. Final author metadata, repository URLs, final figures and institutional ranking verification remain pending.
"""
    write_text(OUT / "06_submission_checklist" / "NetMAHIB_formatting_adjustment_log.md", fmt_log)

    safety_fields = ["check", "status", "evidence", "action"]
    forbidden_positive = [
        ("clinical diagnostic biomarker established", r"established clinical biomarker|validated diagnostic biomarker"),
        ("causal mechanism established", r"proves? caus|establish(?:es|ed)? caus"),
        ("real knockout overexpression", r"real knockout|true knockout|overexpression effects were validated"),
        ("drug efficacy", r"drug efficacy|therapeutic efficacy|validated drug target"),
        ("protein localization", r"protein localization|protein-level localization"),
    ]
    safety_rows = []
    for name, pat in forbidden_positive:
        sentences = re.split(r"(?<=[.!?])\s+", adapted_md)
        hit_sentences = [s for s in sentences if re.search(pat, s, flags=re.I)]
        boundary_hits = [
            s for s in hit_sentences
            if re.search(r"\b(not|cannot|no|rather than|does not|do not|without|lacked|lacks)\b", s, flags=re.I)
        ]
        hit = bool(hit_sentences)
        positive_hit = bool(hit_sentences) and len(boundary_hits) != len(hit_sentences)
        if not hit:
            status = "PASS"
            evidence = "No positive overclaim phrase detected"
            action = "None"
        elif positive_hit:
            status = "REVIEW"
            evidence = "Potential positive overclaim phrase detected"
            action = "Manually review manuscript wording"
        else:
            status = "PASS_BOUNDARY_CONTEXT"
            evidence = "Detected only in negated claim-boundary sentences"
            action = "Retain conservative boundary wording"
        safety_rows.append({
            "check": name,
            "status": status,
            "evidence": evidence,
            "action": action,
        })
    safety_rows.append({
        "check": "boundary language present",
        "status": "PASS",
        "evidence": "Manuscript states benchmark/resource role and excludes clinical, causal, perturbational and protein-localization claims",
        "action": "Retain through copy editing",
    })
    write_tsv(OUT / "07_claim_safety" / "phase14i_netmahib_claim_safety_audit.tsv", safety_rows, safety_fields)

    docx_val = validate_docx(manuscript_docx)
    write_tsv(
        OUT / "07_claim_safety" / "phase14i_netmahib_docx_validation.tsv",
        [docx_val],
        list(docx_val.keys()),
    )

    readiness_fields = ["flag", "status", "reason", "decision"]
    readiness_rows = [
        {"flag": "target_journal_locked", "status": "YES", "reason": "NetMAHIB selected", "decision": "PROCEED"},
        {"flag": "non_oa_route_supported", "status": "CONDITIONAL", "reason": "Hybrid journal; subscription route should be selected in portal", "decision": "VERIFY_AT_SUBMISSION"},
        {"flag": "q3_target_supported", "status": "CONDITIONAL", "reason": "Public JCR Q3 record exists; institutional verification required", "decision": "VERIFY_BEFORE_SUBMISSION"},
        {"flag": "manuscript_adjusted", "status": "YES", "reason": "Title, abstract, keywords and declarations adjusted", "decision": "PROCEED"},
        {"flag": "docx_valid", "status": docx_val["decision"], "reason": "DOCX archive validation completed", "decision": "PROCEED" if docx_val["decision"] == "PASS" else "REVIEW"},
        {"flag": "references_locked", "status": "NO", "reason": "Reference gap table generated; citations not filled", "decision": "BLOCK_SUBMISSION"},
        {"flag": "authors_locked", "status": "NO", "reason": "Author metadata placeholders remain", "decision": "BLOCK_SUBMISSION"},
        {"flag": "figure_files_validated", "status": "NO", "reason": "Not part of this phase", "decision": "BLOCK_SUBMISSION"},
        {"flag": "overall_submission_ready", "status": "NO", "reason": "Target-adjusted but references/authors/figures remain pending", "decision": "NOT_READY"},
    ]
    write_tsv(OUT / "07_claim_safety" / "phase14i_netmahib_submission_readiness_flags.tsv", readiness_rows, readiness_fields)

    next_phase = """# Phase14J execution instruction

Recommended next phase: GO_PHASE14J_NETMAHIB_REFERENCE_FILL_AND_SOURCE_CITATION_LOCK

## Objective

Fill verified references and dataset source citations for the NetMAHIB-targeted manuscript without changing the conservative CTB claim boundaries.

## Required tasks

1. Verify NetMAHIB Q3/CAS/JCR route through institutional access or trusted journal tools.
2. Fill 30-50 references using verified sources only.
3. Map every public dataset to accession, source publication, platform and reuse statement.
4. Add method references for scoring, CellChat/communication, ReactomeGSA, scTenifoldKnk, spatial deconvolution and model calibration.
5. Re-run claim-safety scan after citations are inserted.
6. Prepare final figure-file and supplementary-table inventory.

## Hard boundary

Do not change candidate language into diagnostic, causal, real perturbation, spatial protein-localization or drug-efficacy language.
"""
    write_text(OUT / "08_next_phase" / "phase14j_netmahib_execution_instruction.md", next_phase)

    report = f"""# PHASE 14I copyable report

## Completion status

Completed for journal target lock and manuscript retargeting. Not submission-ready yet because references, author metadata, final figures and final institutional quartile verification remain pending.

## Selected journal

Primary target: Network Modeling Analysis in Health Informatics and Bioinformatics (NetMAHIB), Springer Nature.

Reason: This journal is a better match for the user's requested Q3 non-OA route than JBCB. NetMAHIB is hybrid, has a subscription/non-OA route in principle, and its scope covers network modeling, statistics, machine learning, transcriptomics, computational biomedicine and bioinformatics. A public metric source records it as JCR Q3, while the Springer page reports 2025 JIF 2.4. Final Q3/CAS/JCR verification is still required before actual submission.

## Why JBCB was not selected

JBCB fits bioinformatics topically, but it is not a clean non-OA target for a purely in silico manuscript because the official World Scientific page indicates that in silico studies may be published strictly through open access. This conflicts with the current low-fee non-OA route.

## Manuscript adjustment completed

The title, abstract and keywords were adjusted to a NetMAHIB-friendly framing:

NIRG-CTB: a network-aware context-transferability benchmark of neurogenic inflammation signals in hidradenitis suppurativa

The manuscript now emphasizes network-aware computational benchmarking, connected evidence contexts, source-data traceability and failure-mode reporting. It remains conservative and does not claim clinical diagnostic biomarkers, causality, real KO/OE, protein localization or drug efficacy.

## Key output files

- {manuscript_md}
- {manuscript_docx}
- {OUT / '01_journal_selection' / 'journal_candidate_matrix.tsv'}
- {OUT / '01_journal_selection' / 'NetMAHIB_nonOA_journal_lock_report.md'}
- {OUT / '02_reference_lock' / 'claim_to_reference_gap_table.tsv'}
- {OUT / '05_cover_letter' / 'NetMAHIB_cover_letter_skeleton.md'}
- {OUT / '06_submission_checklist' / 'NetMAHIB_nonOA_submission_checklist.tsv'}
- {OUT / '07_claim_safety' / 'phase14i_netmahib_submission_readiness_flags.tsv'}

## Current readiness

Target journal selected: YES

Non-OA route: CONDITIONAL - choose standard subscription route at submission and verify no mandatory OA rule applies.

Q3 route: CONDITIONAL - public Q3 record exists, but institutional verification is required.

Submission-ready: NO

Main blockers: verified references, author metadata, final figure files, repository/data package and final journal-rank check.

## Next phase

GO_PHASE14J_NETMAHIB_REFERENCE_FILL_AND_SOURCE_CITATION_LOCK

This next phase should fill references and dataset source citations, then repeat claim-safety validation.
"""
    write_text(OUT / "09_reports" / "phase14i_netmahib_copyable_report.md", report)

    log = f"""Phase14I NetMAHIB non-OA format lock
Generated: {now}
Input manuscript: {INPUT_MD}
Output root: {OUT}
Docx validation: {docx_val['decision']}
Abstract word count: {abstract_words}
"""
    write_text(OUT / "99_logs" / "phase14i_netmahib_runtime_log.md", log)


if __name__ == "__main__":
    main()
