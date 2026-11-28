# Revision (2026): figures rebuilt in R

R code for the revised figures of "The Natural History of Glioblastoma in Multiple Sclerosis Patients" (BJC Reports revision). The original Python scripts in the repository root are kept for reference.

## Contents
- `R/00_setup.R` - shared theme, layout, table-forest and statistics helpers
- `R/00_make_case_publication_year.R` - builds `data/case_publication_year.csv` from the raw data file
- `R/figure1.R` - Figure 1: overall survival, TriNetX comparison, unadjusted Cox models
- `R/figure2.R` - Figure 2: MS disease-modifying therapy, publication year and treatment received
- `R/figure3.R` - Figure 3: brainstem/pons lesions; unadjusted, EDSS-adjusted and RT + TMZ-adjusted Cox models
- `R/check_brainstem_rt_tmz.R` - standalone check of the brainstem HR before and after adjustment for RT + TMZ
- `prep/00_prepare_data.py` - builds `data/analysis_dataset.csv` from the raw data file
- `stats_output_R/` - every number shown in the figures (aggregate results only), plus `sessionInfo.txt`
- `figures_R/` - figure PDFs

## Data
The input data (published case reports, n = 25) are not stored in this repository; they are available from the authors on request. Place them in `revision_R/data/`:
`MS_GBM_literature_cases_raw.xlsx`, `analysis_dataset.csv`, `case_publication_year.csv`, `trinetx_summary.csv`
(and `MS_GBM_all25_with_exclusions.csv` for the check script).

## How to run (from `revision_R/`)
R >= 4.3 with survival, ggplot2, dplyr, readr, readxl, systemfonts, ragg, png.

    Rscript R/00_make_case_publication_year.R
    Rscript R/figure1.R      # must run first: writes the table column positions reused by figures 2 and 3
    Rscript R/figure2.R
    Rscript R/figure3.R

## Conventions
- Median survival = first time the Kaplan-Meier estimate falls to 0.5 or below; † marks medians where the estimate equals exactly 0.50 over a stretch.
- 95% CIs for survival use the log-log transformation; Cox models use Efron ties; P values are Wald tests.
- RT + TMZ-adjusted model: complete cases (RT + TMZ status known), n = 17, 15 deaths.
