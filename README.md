# Code repository for the Manuscript: Autologous hematopoietic stem cell transplantation stabilizes retinal atrophy in multiple sclerosis (https://doi.org/10.1093/braincomms/fcag336)

This repository contains the R code used for the main statistical analyses, sensitivity analyses, summary tables, and figures for the manuscript (https://doi.org/10.1093/braincomms/fcag336).

The repository is intentionally code-only. Raw clinical and imaging datasets are not included because they contain sensitive or potentially identifiable patient-level information. Before public sharing, local paths and potentially identifying file locations were removed, and the scripts were converted to use repository-relative paths.

## Repository structure

```text
.
├── README.md
├── run_all.R
├── R/
│   └── install_packages.R
├── data/
├── results/
│   └── .gitkeep
└── scripts/
    ├── 01_primary_ahsct_vs_control/
    ├── 02_rrms_prepost/
    ├── 03_post_ahsct_subtypes/
    ├── 04_baseline_subtype_comparisons/
    ├── 05_edss_ordinal_outcomes/
    ├── 06_neda3/
    ├── 07_hetoms_cohort_counts/
    └── 08_baseline_ahsct_vs_control/
