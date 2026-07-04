# Data availability

This GitHub code release does not redistribute raw GEO matrices, single-cell objects, or large derived result files.

Public datasets are listed in `metadata/data_manifest.tsv`. The expected workflow is:

1. run the dataset inventory scripts;
2. download public GEO data through the provided R scripts where possible;
3. manually place any datasets that cannot be downloaded automatically under `data/raw/`;
4. keep large derived objects under `results/objects/`, which is excluded from Git.

Human-only filtering is mandatory for the manuscript-facing analysis.