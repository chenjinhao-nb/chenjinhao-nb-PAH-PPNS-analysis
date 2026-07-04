# Reproducibility checklist

- [ ] Run `Rscript scripts/run_main_workflow.R --stage environment`.
- [ ] Confirm `config/config.yaml` points to local writable `data/` and `results/` directories.
- [ ] Confirm all datasets in `metadata/data_manifest.tsv` are appropriate for the human-only analysis.
- [ ] Confirm optional packages are installed before running optional modules.
- [ ] Run stages in the README order.
- [ ] Before upload, update `CITATION.cff` authors/title/DOI.
- [ ] Choose a license and replace `LICENSE_TO_CHOOSE.md` with the final license.