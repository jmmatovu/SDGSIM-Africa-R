# SDGSIM-Africa-R

This is a pure-R version of the SDGSIM / MAMS country models of the SDGSIM-Africa Excel apps. It covers 39 African countries and contains:

- the recursive-dynamic CGE model with its SDG and education modules;
- poverty indicators and a microsimulation;
- a Shiny app;
- a builder for the country datasets.

The primary source for the port is the GAMS model and data of the Excel apps (`SDGSIM-Africa/<Country>/model/*.gms`, `datasets/<Country>2017/*.xlsx`). The Julia version was used as a translation aid only. The R results are validated against the GAMS results of the Excel apps (see "Validation" below).

## Start

On Windows, double-click `start_app.bat` (here or in `countries/<Country>/`). It finds R (on `PATH`, in the registry or under `C:\Program Files\R`), installs any missing packages on the first start, and opens the app in the browser. Keep its window open while you use the app. From a terminal:

```
Rscript install_packages.R        # once: jsonlite readxl cellranger Matrix writexl openxlsx shiny DT plotly
Rscript start_app.R               # SDGSIM Studio on http://127.0.0.1:8070
Rscript run_base.R Uganda         # calibration + base run without the app
```

In R, from this folder:

```r
source("R/sdgsim.R")
calibrate("Uganda")
id <- run("Uganda", c("health+", "tariff-cut"))
results("Uganda", id, "macro")
```

The public API is described in [API.md](API.md).

## Layout

| Folder | Content |
|---|---|
| `R/` | Model code. `gams.R` (sparse parameters and sets), `expr.R` (expression tape, exact sparse Jacobian), `mcp.R` (MCP solver), `data.R` (workbook reader), `calib*.R` (SAM treatment and calibration, mod.gms), `closure*.R` (closures, fixed variables), `model*.R` (equations), `dynamics.R` (year-by-year solution, calibration sequence, base), `scenarios.R` (shocks to GAMS sim parameters to the simulation), `reports.R`, `poverty.R`, `microsim*.R`, `api.R`, `compare.R` (comparison with GAMS) |
| `app/` | Shiny app (`app.R`, `ui.R`, `server_*.R`). Long jobs run in a separate R process (`job.R`). |
| `countries/<C>/` | `datasets/` (input workbooks), `scenarios.json`, `settings.json`, `results/<run_id>/` |
| `builder/` | Dataset builder (R port of the Python builder) and `examples.json` (the 12 example scenarios of the Excel apps) |
| `test/` | `validate.R` / `validate_all.R` (comparison with GAMS), `run_examples.R` (12 examples through the API), `app_smoke.R` (headless app test), `reference/<C>/` (GAMS results as CSV, extracted with gdxdump), `validation_<C>.csv`, `validation_summary.csv` |
| `package_countries.R` | Writes self-contained single-country folders (`Rscript package_countries.R all`) |

## The model in R

- **Data.** The two input workbooks of each country (`<iso>-general-data.xlsx`, `<iso>-sdg-data.xlsx`) are read with readxl. They take the role of gdxxrw and data1/data2.gms.
- **Calibration.** Calibration follows mod.gms:
  - SAM netting, scaling and cross-entropy balancing (sambal.inc);
  - parameters and the SDG and education logistic functions;
  - TFP calibrated to the GDP growth targets with GDP fixed (1-multi-fixgdp);
  - the reference path ref0 with TFP fixed;
  - the redefinitions at the end of mod.gms and par-redefn-0.inc, which give the base of the simulations.
- **Solution.** The model is solved year by year as a mixed complementarity problem. The equation/variable pairs are those of the GAMS MODEL statement; a pair is dropped when its variable is fixed. The remaining equations are paired with the remaining free variables.
- **Solver** (`R/mcp.R`). The solver is a semismooth Newton method on the Fischer–Burmeister reformulation:
  - Armijo line search, with a Levenberg–Marquardt / proximal fallback;
  - exact sparse Jacobian from an expression tape, computed with one sparse triangular solve per iteration: J = S'(I−L)⁻¹E;
  - sparse LU from the Matrix package;
  - convergence when max |Φ| ≤ 1e-8;
  - stall recovery: if ψ = ½‖Φ‖² falls by less than 1% over 5 iterations while bounded variables are outside their bounds (a local minimum of the merit function), they are projected onto the bounds and the iteration continues.
  - fallbacks for a failed year:
    1. a smoothing homotopy: the smoothed FB function √(a²+b²+2ε²)−a−b is solved for ε = 1e-2 … 1e-6, and then exactly;
    2. a restart from the linear extrapolation 2·x(t−1) − x(t−2) of the two previous solutions.

    These fallbacks are needed for Central African Republic, Congo and Guinea (the calibration with GDP fixed). In converging years they are never used.
  
  Only UERAT has a lower bound (WFCONST is a =G= equation) and only WFDISTCAP an upper bound (QFCAPLOWLIM is =L=).
- **Start values.** Start values are the previous-year solution (var-init-t2.inc). Simulations start from the base path (start_L0).
- **Scenarios** use two layers, as in the Excel apps:
  1. The shocks of `scenarios.json` (param, items, from, to, mode, value, profile) are turned into the GAMS simulation parameters of isi-sim.inc (alphavagsim, govspndgdpsim, govspndrulesim, govrecgdpsim, govrecrulesim, ngovpaygdpsim, taxratesim, pwmsim, pwesim, govclossim, …). Base-path values are used outside the shock years.
  2. These parameters are applied with the semantics of par-defn-sim.inc and macclos.inc. For example, `PWM.FX = PWM00·pwmsim(t)/pwmsim(tmin)`.
  
  For Uganda, layer 1 reproduces the isi-sim.inc written by the Excel app to within 1e-7.

## Validation

`Rscript test/validate.R <Country> [scenarios]` compares every model variable, at every index of the model domain, with the GAMS report parameters `<VAR>X`. These are taken from the `rep1-disp-gdx.gdx` of the Excel app (base results: `work/<C>2017`; Uganda examples: `results/Uganda2017_20261207-1639`), extracted to CSV with gdxdump.

The relative difference is computed as |R − GAMS| / max(|GAMS|, 1). The tolerance is 1e-5.

The results are in `test/validation_summary.csv` and `test/validation_<C>.csv`.

## Microsimulation

The microsimulation is top-down with behaviour (persons, households or synthetic tier) and uses common random numbers (seed + year).

R uses its own Mersenne-Twister stream, so individual draws differ from the Julia version. Results agree statistically, not bitwise. With 5 iterations the national headcounts differ by sampling noise of the order of 0.1 percentage points. Without survey microdata (synthetic tier) the microsimulation is deterministic.

## Distributive analysis (DASP)

After every microsimulation the simulated households are analysed with the methods of DASP (Distributive Analysis Stata Package, Araar and Duclos; R port `daspr` 0.1.0, GPL-3): 47 analyses in 12 modules - inequality, poverty, curves, decomposition, dominance, polarization, pro-poor growth, targeting, poverty elasticities, progressivity and incidence, tools, multidimensional - each with chart, table, standard errors where the method provides them, and an Excel report. App menu **Results > Distribution (DASP)**; code `R/daspr/` (package files), `R/dasp_fast.R`, `R/dasp_report.R`; functions `run_dasp`, `dasp_results`. Files `dasp_*.csv` and `SDGSIM-DASP-<run>.xlsx` in `results/<run_id>/microsim/`. Analyses that need regions, income sources or a second scenario are listed only where these exist. Standard errors cover sampling only, without survey clusters and model uncertainty. See [docs/SDGSIM-DASP-Guide.pdf](docs/SDGSIM-DASP-Guide.pdf).

## Dataset builder

`builder/` is the R port of the Python builder of SDGSIM-Africa. It uses no GAMS, Excel or Python.

| File | Content |
|---|---|
| `gtap_sam.R` | GTAP 11b SAM of a region → raw SDGSIM SAM; cleaning and least-squares balancing |
| `build_country.R` | SAM restructuring (government functions, labour by education, rural/urban households, capital accounts, WDI transfers and taxes), household parameters, build log |
| `workbooks.R`, `wbwriter.R` | The two input workbooks in the SDGSIM Studio layout (openxlsx); assumptions in red |
| `download_wdi.R` | World Bank API download → `data/wdi/wdi_long.csv` |
| `surveys.R` | Safe extraction of survey zips (`utils::unzip`, no execution) and LES / poverty estimation; needs `haven` (optional) |
| `build.R`, `check_build.R` | Command line; rebuild all countries and compare them with the shipped workbooks (`build_check.csv`) |

```
Rscript builder/build.R uga                 # -> builder/out/Uganda/
Rscript builder/build.R uga --install       # -> countries/Uganda/datasets/
Rscript builder/check_build.R               # all countries, comparison with the Python-built workbooks
```

The inputs are read-only:
- GTAP files in `D:/EDIP/Data/MRIO/GTAP` (environment variable `SDGSIM_GTAP`);
- `builder/data/` (WDI, survey parameters, and the Sierra Leone label list from gdxdump, which replaces the `gdx_labels()` call to gdxdump).

The GAMS `.inc` load files of the Python builder are not written, because the R model reads the workbooks directly.
