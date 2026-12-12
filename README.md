# Published cystatin C testing rules in two US national surveys (NHANES)

Analysis code for the paper "Published Cystatin C Testing Rules and Changes in Chronic Kidney Disease
Classification in 2 US National Surveys".

Paper: *(citation and DOI to be added on acceptance)*

The study asks which adults should have cystatin C measured. It applies fixed, published testing rules
without refitting to adults aged 20 years or older with measured cystatin C in two independent US national
surveys: NHANES 1999-2002 (main survey, n=4,040) and NHANES III 1988-1994 (second survey, n=6,575). For each
rule it estimates the share of adults tested, the share of all changes in CKD status (eGFR below or above
60 mL/min/1.73 m2) found when eGFRcr-cys replaces eGFRcr, and the number of tests per change found. It also
examines changes in KDIGO risk category and in eGFR-based drug and referral thresholds, mortality by
eGFRcr-cys within each rule, and whether adults newly below 60 with eGFRcr-cys differ in DXA body composition.

The strategies compared are: KDIGO 2012 (eGFRcr 45-59 and UACR below 30 mg/g); Shlipak (eGFRcr 60-74 and UACR
below 30 mg/g); Lees and Shlipak (age older than 65 years and eGFRcr 45-74, any UACR); the Peralta score; a
combined window (eGFRcr 45-74 and UACR below 30 mg/g); and testing everyone.

`run_all.R` produces every result table and figure of the paper from the raw public files, and the analytic
datasets with their data dictionary.

## Data sources

All sources are public and are used unmodified, https://wwwn.cdc.gov/nchs/nhanes/:

- NHANES 1999-2000 and 2001-2002 demographics, examination, laboratory and questionnaire files, the
  surplus-serum cystatin C files (`SSCYST_A`, `SSCYST_B`) and the whole-body DXA multiple-imputation files
  (`DXX`, `DXX_B`)
- NHANES III 1988-1994 adult, examination and laboratory files with their SAS layout files, and the
  surplus-serum cystatin C file (`SSCYSTAT`)
- the 2019 public-use linked mortality files for NHANES III, 1999-2000 and 2001-2002

`data/reference/raw_file_inventory.csv` lists the 38 raw files with source address, size and SHA-256
checksum. `code/01_download_nhanes.R` downloads any file missing from `data/raw/` and checks every file
against its checksum. The raw files (about 430 MB) are not tracked in Git; see `data/raw/README.md`.

## Analytic datasets

`data/analytic/Analytic_NHANES_1999_2002.csv` (5,263 records) and `data/analytic/Analytic_NHANES_III.csv`
(7,596 records) hold every participant with a positive surplus-serum cystatin C weight, with the survey design
variables, calibrated creatinine and cystatin C, the three eGFR equations, UACR, covariates, mortality
follow-up and the analytic-sample indicator (`domain`; 4,040 and 6,575 participants).
`data/dictionary/data_dictionary.csv` describes each column. The survey designs are built on all records of
each file and the analytic sample is selected as a domain.

## Calibration and equations

- Cystatin C: NHANES III, 1.12 x (0.022 + 0.800 x original); NHANES 1999-2002, 1.12 x (original - 0.12)
  (Selvin 2013).
- Serum creatinine: NHANES III, 0.960 x creatinine - 0.184; 1999-2000, 1.013 x creatinine + 0.147; 2001-2002
  as released (Selvin 2007).
- eGFRcr and eGFRcr-cys: race-free CKD-EPI 2021 equations (Inker 2021). eGFRcys: CKD-EPI 2012.

## Requirements

R 4.3.3 with survey 4.2-1, survival 3.5-8, splines, haven 2.5.4 and digest for the analysis; Python 3.13 with the
packages in `environment/requirements-python.txt` (pandas 3.0.5, NumPy 2.5.3, matplotlib 3.11.2) for the figures.
The NHANES III extraction script uses only the Python standard library. The session record
of the last run is in `environment/sessionInfo.txt`. `code/00_setup.R` stops with a list of any missing R
packages. Figures use the Arial font where it is installed.

A complete run of `run_all.R`, with the raw files already downloaded, took 1.2 minutes.

## Layout

```
run_all.R                          runs the whole pipeline in order
code/00_setup.R                    packages and relative paths
code/01_download_nhanes.R          downloads missing raw files from CDC and checks them
code/02_extract_nhanes3.py         reads the NHANES III fixed-width files with their SAS layouts
code/03_build_cohorts.R            calibration, eGFR, covariates, mortality linkage, participant flow
code/04_export_analytic_data.R     analytic datasets
code/analysis/                     one analysis per script (10-15), each writing results/tables/*.csv
code/figures/                      main and supplementary figures, writing results/figures/*.png|tiff|pdf
code/99_verify_outputs.R           checks 98 headline values against the paper
data/reference/                    raw-file inventory and headline values
data/raw/                          raw public files (not in Git)
data/analytic/                     analytic datasets (CSV)
data/dictionary/                   data_dictionary.csv
data/derived/                      intermediate files written by the pipeline (not in Git)
results/tables/                    result CSVs
results/figures/                   figures (PNG; TIFF at 600 dpi with LZW compression; PDF)
results/verification/              headline_check.csv
environment/                       sessionInfo.txt and requirements-python.txt
```

## Survey design and models

All estimates use the NHANES strata, primary sampling units and surplus-serum cystatin C weights (WTSCY4YR for
1999-2002, WTCYPEX6 for NHANES III). Each survey design is built on every record with a positive weight
before the analytic sample is selected as a domain; lonely primary sampling units are adjusted. Shares of
adults tested and of changes found, and tests per change, have 95% CIs from 500 subsampling bootstrap
replicates (seed 20261207) and are screened against the NCHS data presentation standards. Mortality uses
survey-weighted Cox models with follow-up from the examination to death or the end of linkage on 31 December 2019, adjusted for
age (natural spline), sex, race and ethnicity, eGFRcr, log UACR, diabetes, hypertension, cardiovascular
disease, smoking and body mass index. The DXA analysis
uses the five imputed DXA records, fits the survey model in each and pools the estimates with Rubin's rules,
with degrees of freedom that combine the between-imputation and survey design degrees of freedom.

## Where each result comes from

Scripts are in `code/analysis/` and `code/figures/`; outputs are in `results/tables/` and `results/figures/`.

| Paper item | Script | Output |
|---|---|---|
| Results, participants; eFigure 1, participant flow | `03_build_cohorts.R`, `supplement_figures.py` | `flow.csv`, `eFigure1_flow` |
| Table 1 and eTable 1, characteristics by change in CKD status | `10_main_analysis.R`, `12_sensitivity_and_table1.R` | `T1_characteristics.csv`, `T1b_smd.csv` |
| Figure 1, where CKD-status changes occur by eGFRcr | `10_main_analysis.R`, `main_figures.py` | `R8_threshold_map.csv`, `Figure1_where_changes_occur` |
| Figure 2 and eTable 2, testing workload and yield of each strategy | `10_main_analysis.R`, `main_figures.py` | `R1_rules_head_to_head.csv`, `Figure2_workload_and_yield` |
| Figure 3, eFigure 2 and eTable 3, KDIGO risk-category changes | `13_kdigo_risk.R`, `15_risk_changes_outside_window.R`, `main_figures.py`, `supplement_figures.py` | `R5b_kdigo_risk_reclassification.csv`, `R5c_kdigo_risk_change_found.csv`, `S3_risk_changes_by_window.csv`, `Figure3_*`, `eFigure2_*` |
| eTable 4, eGFR-based drug and referral thresholds | `10_main_analysis.R` | `R6_clinical_impact.csv` |
| Figure 4 and eTable 5, mortality within each strategy and by direction | `10_main_analysis.R`, `main_figures.py` | `R2_within_rule_mortality.csv`, `R2b_direction_mortality.csv`, `Figure4_mortality_forest` |
| Results, direction of change by race and ethnicity | `14_direction_by_race.R` | `S2_direction_by_race.csv` |
| eTable 6, Peralta score cut points | `10_main_analysis.R`, `12_sensitivity_and_table1.R` | `R9_peralta_operating_point.csv`, `S1_peralta_cutpoints.csv` |
| eFigure 3, subgroups | `10_main_analysis.R`, `supplement_figures.py` | `R7_subgroups.csv`, `eFigure3_subgroups` |
| eTable 7, body composition and mortality after DXA adjustment | `11_dxa_check.R` | `R3_dxa_fat_or_filtration.csv`, `R3_dxa_counts.csv`, `R4_dxa_adjusted_mortality.csv` |
| Supplementary Data, analytic datasets | `04_export_analytic_data.R` | `data/analytic/*.csv`, `data/dictionary/data_dictionary.csv` |

`10_main_analysis.R` also writes `checks_main.csv`, internal consistency checks of the main results, and
`R5_kdigo_G_reclassification.csv`, the eGFR category cross-classification, which the paper does not report.

## Verification

`code/99_verify_outputs.R` compares 98 headline values (participant flow, the share of CKD-status changes each
strategy finds and its tests per change, the within-strategy hazard ratios and the DXA-adjusted hazard ratios)
with `data/reference/headline_values.csv`, the values reported in the paper. It also checks that every row of
`checks_main.csv` passes and that every result table and figure exists, writes
`results/verification/headline_check.csv`, and stops on any difference. In the last complete run from the raw
files, all 98 values matched, all result tables were identical to the reported results, and the PNG and TIFF
figures were pixel-identical.

## License

MIT; see `LICENSE`. NHANES data are public-use data from the National Center for Health Statistics.
