# saliva-covid-metallomics

## About

Reproducible R pipeline for quality control, distribution diagnostics, and group
comparison of a salivary ICP-MS trace-metal panel (23 elements) in a SARS-CoV-2
positive vs negative study. Metals are sulfur-standardised (X/S) and log10-transformed;
the code produces the normality diagnostics, limit-of-detection / blank QC, and
Positive-vs-Negative tests, and includes a sensitivity analysis across alternative
sample-set definitions. Figures are publication-ready (Okabe-Ito, colour-blind safe).

Data are not distributed with this repository — see the data note below.

## What it produces

| Output | Description |
|---|---|
| `Cu_distribution_hero`, `diagnostics_all_metals.pdf` | Each metal in four states (raw → log10 raw → X/S → log10 X/S), histograms + boxplots, Shapiro-Wilk p per panel |
| `normality_by_metal.csv`, `normality_summary` | Shapiro-Wilk + skewness, raw vs log10(X/S), every metal |
| `blanks_LOD_by_metal.csv`, `blank_vs_signal` | Procedural-blank LOD and %<LOD per element |
| `Cu_sample_set_sensitivity`, `effect_forest_logXS` | Positive-vs-Negative effect under three sample-set definitions |
| `group_comparison_sensitivity.csv` | Welch-t results + median (IQR) per metal per sample set |

## Run

```bash
# 1. generate the analysis CSVs from the source workbook (needs python + openpyxl)
SALIVA_SRC="/path/to/source/workbook/folder" python3 data-raw/00_export_from_xlsx.py

# 2. produce every figure and table (R >= 4.x)
Rscript run_all.R
```

R packages: `ggplot2 dplyr tidyr patchwork scales stringr purrr ggrepel`. No `readxl`
required — the R pipeline reads CSVs written by the export step into `data/`.

## Layout

```
data-raw/00_export_from_xlsx.py   source workbook -> de-identified analysis CSVs
data/metal_metadata.csv           element reference table (committed)
R/00_load.R                       load, reshape, define the four transform states
R/01_diagnostics.R                distribution diagnostics
R/02_normality.R                  Shapiro-Wilk + skewness
R/03_group_tests.R                Positive-vs-Negative + sample-set sensitivity
R/04_blanks_lod.R                 blanks, LOD, %<LOD
R/theme_pub.R                     shared plot theme
run_all.R                         reproduce everything
```

Transform states, per element X (S = sulfur, the normaliser):
`raw` → `log10(raw)` → `X/S` → `log10(X/S)`.

## Data

The per-sample readings are de-identified human-subject data (no names or identifiers)
and are **not** included here. Generate them locally with `data-raw/00_export_from_xlsx.py`
against the source workbook. Confirm data-sharing is permitted before adding any
participant-level data to the repository.
