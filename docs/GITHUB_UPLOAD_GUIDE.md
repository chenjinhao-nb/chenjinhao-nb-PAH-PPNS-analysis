# GitHub upload guide

1. Review `README.md`, `CITATION.cff` and `LICENSE_TO_CHOOSE.md`.
2. Confirm no raw data or large derived objects are present:

   ```bash
   python scripts/check_github_release_integrity.py
   ```

3. Initialize Git:

   ```bash
   git init
   git add .
   git commit -m "Initial reproducible PAH-PPNS analysis code release"
   git branch -M main
   git remote add origin https://github.com/<USER>/<REPO>.git
   git push -u origin main
   ```

4. Do not commit files under `data/`, `results/`, `external_tools/` or `tools/`.
