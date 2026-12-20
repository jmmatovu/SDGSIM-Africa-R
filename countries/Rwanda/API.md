# SDGSIM-Africa-R API

Load the API with `source("R/sdgsim.R")` from the project folder, or from a packaged country folder.

All paths go through `country_dir(c)`:
- In the multi-country layout this is `countries/<c>`.
- In single-country mode it is the folder itself. Single-country mode applies to a packaged country folder, or when the environment variable `SDGSIM_COUNTRY_DIR` is set.

## Countries and data

| Function | Returns |
|---|---|
| `countries()` | Character vector of country folders, or the single country. |
| `country_info(c)` | List: `name`, `iso`, `dataset`, `base_year`, `years`, `survey`, `gdp_usd_mn`, `population`, `n_accounts`. |
| `load_data(c)` | Data environment of the input workbooks: `sets`, `msets`, `pars`. Cached by file time. |
| `sam(c)` | Base-year SAM as `data.frame(row, col, value)`. |

## Settings and scenarios

| Function | Returns / does |
|---|---|
| `settings(c)` / `save_settings(c, d)` | Settings: `final_year`, `rep_first`, `rep_last`, `pov_years`, `microsim_after_run`, `microsim` (`iterations`, `seed`, `occupational_choice`, `wage_recalibration`, `price_effects`, `macro_consistency`, `years`). Read from `settings.json` merged over the defaults. |
| `scenarios(c)` / `save_scenarios(c, v)` | List of scenarios, each `list(name, description, active, shocks)`. Stored in `scenarios.json`; `base` is required. |
| `shock_catalog()` | Shockable parameters: `id`, `label`, `domain`, `unit`, `modes`, `description`. |
| `domain_items(c, domain)` | Items of a shock domain: `a`, `c`, `h`, `f`, `tax`, `gov`. |

A shock has these fields:

```json
{ "param": "pwm", "items": ["c-petr"], "from": 2025, "to": 2027, "mode": "pct", "value": 40,
  "profile": { "2025": 40, "2026": 25, "2027": 10 } }
```

- `mode` is one of:
  - `pct`: % change from the base path;
  - `add`: percentage points;
  - `abs`: level in %;
  - `growth`: annual growth in %.
- `profile` (optional) gives the size by year (the shock matrix). It replaces `value`/`from`/`to`.
- `to: null` means "to the final year".

## Runs

| Function | Returns / does |
|---|---|
| `calibrate(c, progress)` | Runs the calibration and the reference path. Writes `results/calib/` (tables, `run.json`). Returns the run info. |
| `run(c, scenario_names, final_year = NULL, progress)` | Solves the base and the chosen scenarios year by year. Writes `results/<run_id>/`. Returns `run_id` (`yyyymmdd-HHMMSS`). |
| `runs(c)` | `run.json` of every run, newest first: `run_id`, `country`, `scenarios`, `started`, `finished`, `status`, `message`, `solves`, `years`, `microsim`. |
| `results(c, run_id, table)` | One result table as a data.frame. `table` is one of `macro`, `meso`, `gov`, `sdg`, `education`, `poverty`, `labour`, `solve`, `microlink`. |
| `indicators(table)` | Indicator catalogue of a table: `indicator`, `label`, `unit`, `group`. |
| `get_base(c)` | Calibrated base for the session (cached): `C`, `Rref`, `infos`, `P`, `L0`, `rules`, `PC`. |

`progress` is a function `(message, fraction)`.

Columns of the result tables, the same as in the Julia version:

| Table | Columns |
|---|---|
| `macro`, `gov`, `sdg` | `scenario, year, indicator, value` |
| `meso` | `scenario, year, group, item, indicator, value` |
| `education` | `scenario, year, cycle, indicator, value` |
| `poverty` | `scenario, year, household, indicator, value` |
| `labour` | `scenario, year, factor, indicator, value` |
| `solve` | `scenario, year, status, iterations, residual, seconds` |
| `microlink` | `scenario, year, var, item, value` |

## Microsimulation

| Function | Returns / does |
|---|---|
| `microsim_info(c)` | `available`, `tier` (`persons` / `households` / `synthetic`), `survey`, `survey_year`, `households`, `persons`, `welfare_unit`, `notes`. |
| `microsim(c, run_id, iterations = 5, seed = 20240101, occupational_choice = TRUE, wage_recalibration = TRUE, price_effects = TRUE, macro_consistency = TRUE, years = NULL, progress)` | Writes `results/<run_id>/microsim/`: `summary`, `deciles`, `gic`, `labour`, `income`, `shocks` (CSV), `info.json`, `log.txt` and `SDGSIM-Microsim-<c>-<run_id>.xlsx`. |
| `microsim_results(c, run_id, table)` | One microsimulation table, or `"info"` (list). |
| `run_dasp(c, run_id, options = list(), progress)` | Distributive analysis (DASP) of the simulated households; runs by itself after `microsim` (`dasp = FALSE`: not). Options: line_factor, year, relative_line, partition, transfer_pct, cutoff_k, modules. |
| `dasp_results(c, run_id, table)` | `"index"`, `"tables"`, `"curves"`, `"notes"` (data frames) or `"info"` (list). |
| `has_dasp(c, run_id)`, `can_dasp(c, run_id)` | Results exist / the input of the analysis exists. |

## Lower level

- `prepare(D)`, `calibrate_params(C)`, `calibrate_sdg(C)` and `calibrate_model(C)` run the calibration steps.
- `base_from_ref0(Rref)` builds the base of the simulations from the reference path.
- `shocks_to_simpars(C, base, shocks)` converts shocks to GAMS sim parameters.
- `apply_simpars(C, base, SP)` and `run_simulation(C, base, SP)` apply the sim parameters and solve the simulation.
- `read_isi_sim(file, sim)` reads the sim parameters of a sim from a GAMS isi-sim.inc file.
- `read_reference(dir)` and `compare_levels(R, ref)` read the GAMS reference results and compare a run with them.
