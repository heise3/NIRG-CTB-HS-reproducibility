from pathlib import Path
import re
import sys

root = Path(__file__).resolve().parents[1]
required_dirs = [
    "source_data",
    "supplementary_tables",
    "figures",
    "workflow_reference_scripts",
    "docs",
]
problems = []
for d in required_dirs:
    if not (root / d).exists():
        problems.append(f"missing directory: {d}")

counts = {
    "source_data_files": len(list((root / "source_data").glob("*"))) if (root / "source_data").exists() else 0,
    "supplementary_files": len(list((root / "supplementary_tables").glob("*"))) if (root / "supplementary_tables").exists() else 0,
    "svg_figures": len(list((root / "figures").rglob("*.svg"))) if (root / "figures").exists() else 0,
    "png_figures": len(list((root / "figures").rglob("*.png"))) if (root / "figures").exists() else 0,
    "pdf_figures": len(list((root / "figures").rglob("*.pdf"))) if (root / "figures").exists() else 0,
    "workflow_scripts": len(list((root / "workflow_reference_scripts").glob("*"))) if (root / "workflow_reference_scripts").exists() else 0,
}

privacy_patterns = [
    r"17608453514",
    r"1815740354@qq\.com",
    r"1371719574@qq\.com",
    r"C:\\Users\\Re",
    r"Author list: to be completed",
    r"\[repository URL\]",
]
text_suffixes = {".md", ".txt", ".tsv", ".csv", ".py", ".R", ".r", ".Rmd", ".ps1", ".sh", ".yml", ".yaml", ".json"}
hits = []
for path in root.rglob("*"):
    if path.is_file() and path.suffix in text_suffixes:
        if path.name == "validate_release.py":
            continue
        try:
            text = path.read_text(encoding="utf-8", errors="ignore")
        except Exception:
            continue
        for pat in privacy_patterns:
            if re.search(pat, text, re.I):
                hits.append((str(path.relative_to(root)), pat))

if hits:
    for rel, pat in hits:
        problems.append(f"privacy/placeholder hit: {rel} :: {pat}")

print("Release validation counts:")
for k, v in counts.items():
    print(f"- {k}: {v}")

if problems:
    print("\nProblems:")
    for p in problems:
        print(f"- {p}")
    sys.exit(1)

print("\nPASS: release package passed local validation.")
