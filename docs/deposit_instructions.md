# Deposit instructions

Recommended repository name:

`NIRG-CTB-HS-reproducibility`

Recommended short description:

`Processed source data, supplementary tables, figures and workflow scripts for the NIRG-CTB hidradenitis suppurativa neurogenic inflammation benchmark.`

## GitHub upload

If using GitHub Desktop:

1. Add the local `NIRG_CTB_reproducibility_release` folder.
2. Publish repository.
3. Recommended visibility before submission: public, if you are ready to disclose the source-data package.
4. After publishing, copy the GitHub URL into the manuscript Code Availability section.

If using command line after creating an empty GitHub repository:

```bash
git remote add origin https://github.com/<USERNAME>/NIRG-CTB-HS-reproducibility.git
git branch -M main
git push -u origin main
```

## Zenodo archive

After GitHub upload:

1. Go to Zenodo and connect GitHub.
2. Enable the repository.
3. Create a GitHub release, for example `v0.1.0`.
4. Zenodo will archive the release and assign a DOI.
5. Replace the manuscript Code Availability statement with the GitHub URL and Zenodo DOI.

## Manuscript Code Availability wording after deposit

```text
Analysis scripts, processed figure source-data files, supplementary tables and the reproducibility release supporting this manuscript are available at: [GitHub URL]. An archived version is available at Zenodo: [DOI].
```

Before the DOI exists, use:

```text
Analysis scripts, processed figure source-data files, supplementary tables and the reproducibility release supporting this manuscript are available at: [GitHub URL].
```
