# Reproducibility package

## Study

**Conflict exposure and zero-dose immunisation among children in sub-Saharan Africa: an evidence audit**

This package contains the analysis code and derived result tables for the study. It does **not** contain Demographic and Health Surveys (DHS) microdata or raw Uppsala Conflict Data Program (UCDP) event records.

## Contents

- `code/`: Python and R scripts for data preparation, exposure construction, estimation, diagnostics and sensitivity analyses.
- `results/`: derived result tables, administrative-unit crosswalks, variable dictionaries and aggregate summaries.
- `.zenodo.json`: deposit metadata used by the Zenodo-GitHub integration.
- `SHA256SUMS`: SHA-256 checksums for every file in this package except the checksum file itself.

No individual-level DHS records are included. Child-level analysis files are written only to a local working directory and are not part of this package.

## Data availability and acquisition

### DHS microdata

The study uses children's recode files from 11 Demographic and Health Surveys rounds in eight sub-Saharan African countries. DHS microdata are distributed by the DHS Program and are **not redistributed** in this package. Researchers must register with the DHS Program and request the relevant datasets directly:

- DHS Program: <https://dhsprogram.com/>
- Request access: <https://dhsprogram.com/data/Access-Instructions.cfm>

The 11 rounds are Burkina Faso 2021, Cameroon 2018, Democratic Republic of the Congo 2013-14 and 2023-24, Ethiopia 2016 and 2024-25, Kenya 2022, Mali 2018 and 2023-24, Mozambique 2022-23 and Nigeria 2018.

### UCDP conflict events

The exposure measure uses the UCDP Georeferenced Event Dataset, version 26.1. The raw dataset is publicly available from the Uppsala Conflict Data Program and is not duplicated here:

- UCDP: <https://ucdp.uu.se/>
- Downloads: <https://ucdp.uu.se/downloads/>  (select the Georeferenced Event Dataset, version 26.1)

Download the CSV archive and place it at `data/raw/ged261-csv.zip` before running the exposure-construction scripts.

## Software requirements

- Python 3.10 or later; only the Python standard library is used.
- R 4.x.
- R packages: `haven`, `data.table`, `lfe`.

The scripts use relative paths or environment variables. No absolute path is required.

## Configuration

Create the following directories before running the pipeline:

```text
data/dhs/       # extracted DHS .DTA files
data/raw/       # UCDP GED 26.1 CSV archive
work/           # local child-level intermediate files (not for redistribution)
results/        # derived outputs
```

Optional environment variables:

| Variable | Default | Purpose |
|---|---|---|
| `STUDY_ROOT` | `.` | Package root |
| `DHS_DTA_DIR` | `data/dhs` | Directory containing DHS `.DTA` files |
| `STUDY_WORK_DIR` | `work` | Local working directory for child-level files |
| `RESULTS_DIR` | `results` | Directory for derived outputs |
| `CHILD_ANALYSIS_CSV` | `work/child_analysis.csv` | Child-level analysis file used by estimation scripts |

## Reproduction workflow

Run commands from the package root.

### 1. Prepare input data

1. Request the 11 DHS rounds from the DHS Program and extract the `.DTA` files to `data/dhs/`.
2. Download UCDP GED version 26.1 and save the CSV archive as `data/raw/ged261-csv.zip`.
3. Confirm that the administrative-unit crosswalks and the unit list are present in `results/`.

### 2. Construct conflict exposure

The package includes two documented routes for exposure construction. Both are retained because they were used at different stages of the analysis.

**Route A - unit-month exposure panel**

```bash
python code/17_build_exposure_panel.py
Rscript code/18_build_child_dataset.R
```

`17_build_exposure_panel.py` reads the UCDP archive, the final administrative-unit crosswalks and `admin1_analysis_units.csv`, and writes `panel_unit_month_exposure.csv`, `panel_exposure_summary.csv` and `panel_unit_aliases.csv`. `18_build_child_dataset.R` then links this panel to the DHS microdata and writes the local child-level analysis file plus an aggregate sample summary.

**Route B - wave-specific unit-month counts**

```bash
python code/13_ucdp_adm1_by_year.py
python code/17_ucdp_unit_month.py
Rscript code/18_build_child_panel.R
python code/19_build_exposure_panel.py
```

`13_ucdp_adm1_by_year.py` produces descriptive country-admin1-year counts. `17_ucdp_unit_month.py` maps UCDP events to analysis units by survey round. `18_build_child_panel.R` builds the child-level base table, and `19_build_exposure_panel.py` attaches the 24-month exposure windows and writes the final local child-level analysis file.

### 3. Estimate the models

After `work/child_analysis.csv` has been created by either route:

```bash
Rscript code/21a_event_study_did_dose.R
Rscript code/21b_diagnostics.R
Rscript code/21c_judgement.R
Rscript code/22_robustness.R
Rscript code/23_wild_bootstrap.R
Rscript code/23b_wild_bootstrap_scalar.R
Rscript code/24_event_study_supplement.R
Rscript code/25_et_decomposition.R
Rscript code/26_country_effects.R
Rscript code/20_panel_sensitivity.R
```

The scripts write the corresponding `ident_*.csv`, `robustness_swap.csv` and `panel_sensitivity_boundary_pm1.csv` files under `results/`.

### 4. Power and minimum detectable effect

```bash
Rscript code/04_power_mde.R
python code/07_pooled_mde.py
```

These scripts produce the power and minimum-detectable-effect tables included in `results/`.

## Result-file index

- `ident_did.csv`: main difference-in-differences estimates and exposure variants.
- `ident_event_study*.csv`: monthly event-study estimates and pre-trend tests.
- `ident_diagnostics.csv`: rank, collinearity and fixed-effect diagnostics.
- `ident_judgement.csv`: prespecified interpretation criteria.
- `ident_country_effects.csv`: country-specific estimates.
- `ident_et_decomposition.csv`: sensitivity to the two Ethiopian rounds.
- `ident_wild_bootstrap*.csv`: wild cluster bootstrap results.
- `robustness_swap.csv`: robustness checks.
- `panel_sensitivity_boundary_pm1.csv`: exposure-window boundary sensitivity.
- `power_mde_pooled.csv`: minimum detectable effects.
- `admin1_map_*_final.csv`: final administrative-unit crosswalks.
- `admin1_match_rate*.csv`: mapping coverage and gate-window checks.
- `panel_variable_dictionary.csv`: variable definitions.

## Interpretation boundary

The study is an evidence audit of a widely assumed policy proposition. The aggregate estimate is imprecise and does not substantiate the assumed harm at policy-relevant effect sizes; it also does not exclude an effect of material magnitude. The package reports the analysis as conducted, including null, imprecise and exploratory results.

## Citation

Please cite the study titled *Conflict exposure and zero-dose immunisation among children in sub-Saharan Africa: an evidence audit* when using this package.

## License

The analysis code and derived result tables in this package are released under the Creative Commons Attribution 3.0 Unported license (`cc-by-3.0`), the corresponding license identifier available in Zenodo. The manuscript itself is published under the Creative Commons Attribution 3.0 IGO license. DHS microdata and raw UCDP records remain subject to their providers' own terms and are not included in this package.
