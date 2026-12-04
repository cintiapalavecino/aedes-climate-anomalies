# Climate anomalies and *Aedes aegypti* oviposition

R code for analysing how weekly temperature and precipitation anomalies relate to *Aedes aegypti* egg-laying activity in **Santo Tomé (Santa Fe, Argentina)** across three dengue seasons: 2021–22 (inter-epidemic), 2022–23 (epidemic) and 2023–24 (epidemic).

> Code for the article accepted in *Medical and Veterinary Entomology* (2026). This repository contains a cleaned version of the scripts used in the study (relative paths, minor fixes); the analyses and results are identical.

## Questions

1. How did weekly minimum and maximum temperatures and precipitation during each transmission season (October–May) depart from the 1991–2020 climatology?
2. How did oviposition (weekly eggs per active ovitrap) vary within and between seasons?
3. Do temperature anomalies have delayed, non-linear effects on oviposition?

## Workflow

| Script | Input (in `data/`) | Description |
|---|---|---|
| `R/01_climate_anomalies.R` | `Data_anomalies.xlsx` | Fits season-specific **GAMs** (Tmin, Tmax) and a **quantile GAM** (median precipitation) to weekly climate anomalies. Produces Fig. 2. |
| `R/02_oviposition_time_series.R` | `Data_ovipostion.xlsx` | Plots the seasonal time series of weekly egg counts (Fig. 3). |
| `R/03_dlnm_climate_oviposition.R` | `Data_dlnm.xlsx` | Fits **distributed lag non-linear models** (`dlnm` cross-bases, lags 0–7 weeks) inside negative binomial models (`glmmTMB`, NB1) with an offset for sampling effort. Includes AIC-based model selection, VIF and `DHARMa` diagnostics, and exposure–response, lag–response and contour plots (Fig. 4). |

## Methods at a glance

- Climate anomaly = weekly observed mean − 1991–2020 mean for the same epidemiological week
- GAMs with season-specific smooths (`mgcv`, REML); quantile GAM for skewed precipitation (`qgam`)
- DLNM: linear exposure for Tmin, natural spline for Tmax, natural spline lag structure (3 df)
- Count model: `total_eggs ~ cb_tmin + cb_tmax + Season + ns(week, 4) + offset(log(active traps))`

## Data

The data used in this study are openly available in Zenodo:
**https://doi.org/10.5281/zenodo.21197910**

Download the three `.xlsx` files and place them in `data/`, keeping the original file names. In `Data_anomalies.xlsx` and `Data_ovipostion.xlsx` the 2021–2022 season is labelled "non-epidemic"; the scripts relabel it as "inter-epidemic", the term used in the article. Each script reads its file directly and reproduces the models and figures of the article.

Each script also contains the original preprocessing steps (switch `USE_RAW_DATA <- TRUE`), which build these weekly datasets from the raw daily climate records (2021–2024 and the 1991–2020 baseline) and the weekly ovitrap counts. These raw files are not redistributed here. Climate data were obtained from [fuente, p. ej. Servicio Meteorológico Nacional].

Run scripts from the repository root; outputs are written to `output/`.

## Main packages

`dplyr`, `lubridate`, `ggplot2`, `cowplot`, `readxl`, `mgcv`, `qgam`, `dlnm`, `splines`, `glmmTMB`, `MASS`, `MuMIn`, `DHARMa`, `car`, `writexl`

## Citation

If you use this code, please cite:

Palavecino, C. C., et al. (2026). Linking climate anomalies and oviposition of *Aedes aegypti* during 2021–2024 in a temperate city of Argentina. *Medical and Veterinary Entomology*. https://doi.org/[DOI del artículo]

Data: https://doi.org/10.5281/zenodo.21197910

## Author

Cintia C. Palavecino, CONICET / Universidad Nacional del Litoral, Argentina
