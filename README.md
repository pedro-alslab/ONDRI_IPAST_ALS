# Interleaved pro- and anti-saccade task (IPAST) as a cognitive screening tool in ALS

Analysis code for:

> Saldanha-Castro et al. *Interleaved Pro and Anti-saccade Task as a Cognitive Screening tool in ALS.* Brain Communications.

## Data

The data are not included in this repository. They were collected in the Ontario Neurodegenerative Disease Research Initiative (ONDRI) foundational study and are available on request from the Ontario Brain Institute's Brain-CODE platform (https://braincode.ca/).

The scripts read the input files from `data/` (or from the folder given in the environment variable `IPAST_DATA_DIR`):

- `MOCA_COHORTS_SPLIT.csv`: ALS and bvFTD participants (`SUBJECT`, `COHORT`, `MOCA_TOTAL`)
- `CTRL_ID_AGESEX_MoCA.csv`: control participants (`SUBJECT`, `AGE`, `SEX`)
- `NPSYCH_ALS_bvFTD.csv`: neuropsychology, ALS and bvFTD
- `OND01_ALS_01_NPSY_MINIMUM_2020DEC16_DATA(in).csv`
- `OND01_ALS_01_NPSY_FULL_2020DEC16_DATA.csv`
- `OND01_FTD_01_NPSY_FULL_2020DEC16_DATA.csv`
- `OND01_ALS_01_EYTK_IPAST_BEHAV_2021MAY20_DATA.csv`
- `OND01_FTD_01_EYTK_IPAST_BEHAV_2021MAY20_DATA.csv`
- `OND01_CTRL4ALS_01_EYTK_IPAST_BEHAV_2021MAY12_DATA_orig.csv`
- `OND01_ALS_01_CLIN_DEMOG_2021JUN28_DATA(in).csv`
- `OND01_FTD_01_CLIN_DEMOG_2021JUN28_DATA.csv`
- `OND01_ALS_01_CLIN_DHX_2018SEP04_DATA.csv`
- `OND01_FTD_01_CLIN_DHX_2020JAN17_DATA.csv`
- `OND01_ALS_02_CLIN_ALSFRSR_2019FEB25_DATA.csv`
- `OND01_ALS_CV_CLIN_CONMED_ANNOTATED_2021FEB03_DATA.csv`

## Running the analysis

From the repository root:

```sh
Rscript run_all.R
```

Results are written to `output/tables/` and `output/figures/`.

## Scripts

| Script | Output |
|---|---|
| `R/00_setup.R` | Packages, file locations and shared functions |
| `R/01_mci_classification.R` | ALS cognitive classification |
| `R/02_table1_demographics.R` | Table 1 |
| `R/03_neuropsychology_tables.R` | Tables 2 and 3 |
| `R/04_ipast_group_comparisons.R` | IPAST group comparisons; Figures 1 and 2 |
| `R/05_logistic_roc.R` | Logistic regression and ROC analysis; Figure 3 |
| `R/06_supp_disease_severity.R` | Supplementary Table S1 |
| `R/07_supp_behaviour_sensitivity.R` | Supplementary Table S2 |
| `R/08_graphical_abstract.R` | Graphical abstract |

## Software

R 4.4.1 with the packages tidyverse, lubridate, naniar, rstatix, ggpubr, cowplot, pROC and ROCR.
