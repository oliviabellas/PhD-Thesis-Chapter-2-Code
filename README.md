# Chapter 2 analytical code

R scripts supporting Chapter 2 of the thesis, *Investigating the Involvement of the Endocannabinoid System in Chemotherapy-Induced Cognitive Impairment* (working title). This repository contains code extracted from the September 2026 Chapter 2 analysis workbook. It covers the PREDiCT study analyses and figures recorded in that workbook.

## Contents

The scripts are arranged by the figure labels and analysis blocks in the source workbook. The table provides the original worksheet and cell range for traceability. The original workbook, participant-level data, saved figures, and precomputed statistical output tables are not included.

| Script | Source worksheet | Source cells |
|---|---|---|
| [`diagnostics_01_normality_residuals.R`](scripts/diagnostics_01_normality_residuals.R) | Normality_residual diagnostics | A1:A150 |
| [`diagnostics_02_qq_plots.R`](scripts/diagnostics_02_qq_plots.R) | Normality_residual diagnostics | E1:E38 |
| [`fig_2_02_fact_cog.R`](scripts/fig_2_02_fact_cog.R) | Fig 2.2_FACT-Cog | A3:A37 |
| [`fig_2_03a_bdnf_longitudinal.R`](scripts/fig_2_03a_bdnf_longitudinal.R) | Fig 2.3A_BDNF | A3:A713 |
| [`fig_2_03bc_bdnf_ci_stratified.R`](scripts/fig_2_03bc_bdnf_ci_stratified.R) | Fig 2.3B-C_BDNF | A3:A1308 |
| [`fig_2_03d_bdnf_fact_cog_correlation.R`](scripts/fig_2_03d_bdnf_fact_cog_correlation.R) | Fig 2.3B-C_BDNF | X3:X17 |
| [`fig_2_03d_bdnf_fact_cog_plot.R`](scripts/fig_2_03d_bdnf_fact_cog_plot.R) | Fig 2.3B-C_BDNF | T3:T111 |
| [`fig_2_04_canonical_ecb_longitudinal.R`](scripts/fig_2_04_canonical_ecb_longitudinal.R) | Fig 2.4_eCBs conc over time | A3:A1307 |
| [`fig_2_05_metabolite_panel_longitudinal.R`](scripts/fig_2_05_metabolite_panel_longitudinal.R) | Fig 2.5_Heatmap & longit 24 met | A2:A1944 |
| [`fig_2_06_canonical_ecb_ci_stratified.R`](scripts/fig_2_06_canonical_ecb_ci_stratified.R) | Fig 2.6_eCBs_NCI vs CI | A3:A1582 |
| [`fig_2_07_metabolite_panel_ci_stratified.R`](scripts/fig_2_07_metabolite_panel_ci_stratified.R) | Fig 2.7_24 met_NCI vs CI | A3:A1691 |
| [`fig_2_08a_correlation_network.R`](scripts/fig_2_08a_correlation_network.R) | Fig 2.8_Heatmap & network | A3:A1071 |
| [`fig_2_08b_network_plot.R`](scripts/fig_2_08b_network_plot.R) | Fig 2.8_Heatmap & network | G3:G1218 |
| [`fig_2_09_01_primary_lmm.R`](scripts/fig_2_09_01_primary_lmm.R) | Fig 2.9_Coupling overtime | M2:M1477 |
| [`fig_2_09_02_reversed_sensitivity_lmm.R`](scripts/fig_2_09_02_reversed_sensitivity_lmm.R) | Fig 2.9_Coupling overtime | T2:T1471 |
| [`fig_2_09_03_coupling_plot.R`](scripts/fig_2_09_03_coupling_plot.R) | Fig 2.9_Coupling overtime | AB2:AB1195 |
| [`fig_2_10_01_primary_ci_lmm.R`](scripts/fig_2_10_01_primary_ci_lmm.R) | Fig 2.10_CI status coupling | A2:A2170 |
| [`fig_2_10_02_reversed_ci_lmm.R`](scripts/fig_2_10_02_reversed_ci_lmm.R) | Fig 2.10_CI status coupling | H2:H1164 |
| [`fig_2_10_03_differential_spearman.R`](scripts/fig_2_10_03_differential_spearman.R) | Fig 2.10_CI status coupling | N2:N2251 |
| [`fig_2_10_04_coupling_plot.R`](scripts/fig_2_10_04_coupling_plot.R) | Fig 2.10_CI status coupling | T2:T613 |

## Running the scripts

The scripts are archived as extracted, not as a self-contained analysis pipeline. Several require data frames or intermediate objects already present in an R session. The workbook does not contain a complete data-import and preprocessing script or a package-version record. Do not assume alphabetical execution order is sufficient.

- Supply the authorised study data and prepare the original input objects (including `df`, `df_fact`, `predict_all`, and `df_plot`) before running the relevant scripts.
- Run the BDNF longitudinal analysis and prepare `df_long` before running the residual diagnostics, followed by the Q-Q plots. The Figure 2.10 reversed-orientation analysis explicitly requires the primary CI-status analysis setup. The Figure 2.8 network scripts also rely on prepared objects (including `df_ci`).
- Some scripts write CSV, XLSX, PDF or figure files into the current working directory. Keep these outputs local unless authorised for release.
- R and the following packages are referenced in the extracted scripts (package versions were not available):

`Hmisc`, `broom.mixed`, `car`, `cowplot`, `dplyr`, `emmeans`, `ggplot2`, `ggraph`, `ggtext`, `grid`, `igraph`, `lme4`, `lmerTest`, `openxlsx`, `parallel`, `patchwork`, `purrr`, `readr`, `stats`, `tibble`, `tidygraph`, `tidyr`

## Data availability and confidentiality

This archive does not distribute the underlying participant-level data. Access to study data is subject to applicable ethics, consent and institutional governance requirements. Do not commit participant-level data or restricted analysis outputs to a public repository.

## Extraction and verification

Code cells were transcribed in row order, retaining their text and blank lines, with spreadsheet-stored numeric literals represented as numeric text. Worksheet headings and adjacent results tables were excluded. No statistical model, plotting instruction or analytic parameter was intentionally changed. The extracted scripts have not been executed or independently validated during this conversion. Confirm the final code and figure mapping against the thesis and the original analytical environment before publication.

## AI assistance

The author should document the nature and extent of AI assistance, statistical review, and validation in the thesis declaration in accordance with institutional requirements.
