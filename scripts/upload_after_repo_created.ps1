# Run from the repository root after creating an empty GitHub repository.
# Replace <USERNAME> with your GitHub username.

git remote add origin https://github.com/<USERNAME>/NIRG-CTB-HS-reproducibility.git
git branch -M main
git push -u origin main

# After the GitHub repository is public:
# 1. Create a GitHub release named v0.1.0.
# 2. Connect the repository to Zenodo.
# 3. Zenodo will generate a DOI for the release.
