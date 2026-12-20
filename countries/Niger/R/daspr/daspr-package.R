#' daspr: Distributive Analysis in R
#'
#' An R port of DASP (Distributive Analysis Stata Package) by Abdelkrim Araar
#' and Jean-Yves Duclos. It provides estimators for poverty, inequality,
#' polarization, pro-poor growth, redistribution/progressivity and
#' multidimensional welfare, together with Lorenz/concentration curves,
#' dominance tests and decompositions. Every estimator reports design-based
#' standard errors and confidence intervals computed by Taylor linearization,
#' accounting for sampling weights, stratification and clustering.
#'
#' @section Main functions:
#' \describe{
#'   \item{Inequality}{[igini], [iatkinson], [ientropy], [icvar], [ineq]}
#'   \item{Poverty}{[ifgt], [iwatts], [isst], [ipov]}
#'   \item{Curves}{[clorenz], [cfgt]}
#' }
#' Additional modules add decomposition, dominance, polarization, pro-poor,
#' targeting, elasticity, progressivity, benefit-incidence, distributive tools,
#' multidimensional and ungrouping commands.
#'
#' @section Survey design:
#' Pass a [dasp_design] to any estimator (or just a `weight=` vector). The
#' design carries sampling weights, strata and PSUs; standard errors are
#' linearized exactly as DASP's `svyset ... ; svy: ...` machinery.
#'
#' @references
#' Araar, A. and Duclos, J.-Y. (2007, 2021). \emph{DASP: Distributive Analysis
#' Stata Package}. PEP, World Bank, UNDP and Universite Laval.
#'
#' @keywords internal
"_PACKAGE"

#' Synthetic household survey
#'
#' A simulated household survey with a stratified, clustered sampling design,
#' used in examples and tests. It is generated data (see `data-raw/`), not real
#' survey data.
#'
#' @format A data frame with 1440 rows and columns:
#' \describe{
#'   \item{hhid}{Household identifier.}
#'   \item{strata}{Stratum (1-6).}
#'   \item{psu}{Primary sampling unit (cluster) identifier.}
#'   \item{weight}{Sampling weight.}
#'   \item{region, area}{Region and urban/rural area (grouping variables).}
#'   \item{hsize}{Household size.}
#'   \item{pcinc, income}{Per-capita income.}
#'   \item{tax, transfer, netinc}{A progressive tax, a transfer, and net income.}
#'   \item{food}{Food expenditure.}
#'   \item{d_income, d_schooling, d_water, d_sanit}{Binary deprivation
#'     indicators (1 = deprived) for multidimensional analysis.}
#' }
"survey"
