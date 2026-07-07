# Release notes v0.1.0

Initial reproducibility release for the NIRG-CTB manuscript package.

Included:

- processed source-data tables for Figure 1-9;
- supplementary tables and combined XLSX bundle;
- main figures in SVG, PNG and PDF;
- workflow reference scripts;
- release manifest with SHA256 checksums;
- local validation script.

Excluded:

- raw sequencing files;
- private submission metadata;
- cover letter;
- phone numbers and private local paths;
- internal long-run logs not needed for manuscript review.

Validation:

`python scripts/validate_release.py` should return PASS.
