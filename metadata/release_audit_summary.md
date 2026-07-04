# GitHub release audit summary

Release folder: PAH_PPNS_GitHub_release_20260704_clean

## Scope

- Human-only PAH-PPNS computational workflow.
- Raw data, large derived objects, figures and result tables are excluded from Git tracking by `.gitignore`.

## File summary

- Total tracked files in GitHub release: 169
- Runner references are checked by `scripts/check_github_release_integrity.py`.

## Key entry points

- README.md
- scripts/run_main_workflow.R
- scripts/check_github_release_integrity.py
- metadata/data_manifest.tsv
- docs/DATA_AVAILABILITY.md
- docs/METHOD_SCOPE_AND_CLAIM_BOUNDARIES.md
- docs/GITHUB_UPLOAD_GUIDE.md

## Upload readiness

- Integrity check passed after clean-up.
- No large raw data, single-cell objects, archives, generated figures, or generated results are included.
- Before public upload, update CITATION.cff author/repository placeholders.
- Choose a license and replace LICENSE_TO_CHOOSE.md with the final LICENSE.