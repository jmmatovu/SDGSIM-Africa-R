# daspr 0.1.0 (copy)

The R files of the package **daspr** 0.1.0, *Distributive Analysis in R*, a port of the Stata package DASP of Abdelkrim Araar and
Jean-Yves Duclos (PEP, World Bank, UNDP, Universite Laval).  Licence: GPL-3 (`LICENSE`; package data in `DESCRIPTION`).
The R files are unchanged copies of the package sources; documentation, tests and the example data are not copied.

They are not installed and not attached: `dasp_load()` in `../dasp_report.R` sources them into their own environment and then applies
`../dasp_fast.R`, which replaces these functions:

| Function | Reason |
|---|---|
| `.dsmdi` | correction: the mean was computed with the weights of other records |
| `.est_ipropoor2d` | correction: the indices that divide by the change of poverty are blank if growth does not change poverty |
| `imbi` | no failure with fewer than three regions or equal regional means |
| `.svyratio_se`, `.delta_var` | blank for an empty group; no NaN from a variance of -1e-20 |
| `dasp_design`, `.subset_design`, `.svy_df`, `.svytotal_var`, `.svytotal_cov`, `.wtd_quantile`, `.quant_groups`, `.der_dens_alpha`, `.ogtpr_best` | speed, same results |
| `sort`, `seq` (only inside this environment) | order of group names independent of the locale; same grids as the Python engine |

Two more errors of the original are avoided by the way the functions are called in `../dasp_report.R`: `bian`, `quinsh`, `imdi` and
`efgt_comp` ignore the weights of `design=` (here `weight=` is also given), and `ifgt(opl = "median")` uses `perc = 0.4` in the
standard error (here `opl = "quantile", perc = 0.5`).
