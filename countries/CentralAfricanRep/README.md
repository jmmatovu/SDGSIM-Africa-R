# SDGSIM-R: CentralAfricanRep

Self-contained R version of the SDGSIM / MAMS model of CentralAfricanRep: recursive-dynamic CGE model with SDG and education
modules, poverty indicators, microsimulation and the SDGSIM Studio app (Shiny).

## Start

On Windows, double-click `start_app.bat` (finds R, installs missing packages, opens the app). Or:

```
Rscript install_packages.R     # once (R >= 4.4): jsonlite readxl cellranger Matrix writexl openxlsx shiny DT plotly
Rscript start_app.R            # SDGSIM Studio on http://127.0.0.1:8070
Rscript run_base.R             # calibration + base run without the app
```

In R, from this folder:

```r
source("R/sdgsim.R")
calibrate("CentralAfricanRep")
id <- run("CentralAfricanRep", c("health+"))
results("CentralAfricanRep", id, "macro")
```

| Folder / file | Content |
|---|---|
| `datasets/` | Input workbooks (`<iso>-general-data.xlsx`, `<iso>-sdg-data.xlsx`); values in red are assumptions |
| `microsim/` | Survey microbase of the microsimulation (if available; otherwise a synthetic population is used) |
| `scenarios.json`, `settings.json` | Scenarios (shocks) and settings |
| `results/<run_id>/` | Results of each run (CSV tables, `run.json`, `microsim/`) |
| `R/`, `app/` | Model code and app |

See API.md for the functions. The model and its validation against the GAMS version are described in the README of SDGSIM-Africa-R.
