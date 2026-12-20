# Household-survey parameters (LES elasticities, Frisch, poverty, Gini, rural/urban consumption). R port of
# builder/surveys/estimate_les_africa.py and extract_zip.py.  Survey zips are UNTRUSTED: survey_unzip() extracts
# selected members into a new empty folder (absolute paths, '..' and drive letters refused; nothing is executed).
# Reading Stata files needs the 'haven' package (optional: Rscript install_packages.R haven).
#   source("builder/builder.R"); estimate_les("<extracted-survey-root>", c("UGA", "MWI"))
# Outputs: builder/data/surveys/<iso>-les-parameters.csv, <iso>-survey-summary.csv, survey_index.csv
# Method: Working-Leser Engel curves by WLS w_ig = a_g + b_g ln(x_i/n_i) + c_g ln(n_i), eta_g = 1 + b_g / mean(w_g),
# Engel aggregation imposed proportionally; Frisch = -36 cpc^-0.36 (US$, WDI PA.NUS.FCRF); poverty and Gini per area.

GROUPS <- c("g_food", "g_hlthedu", "g_housing", "g_durables", "g_other")

survey_unzip <- function(zip, dest, patterns = character(0), list_only = FALSE) {
  m <- utils::unzip(zip, list = TRUE)
  if (list_only) return(m)
  n <- gsub("\\\\", "/", m$Name)
  bad <- startsWith(n, "/") | grepl(":", n, fixed = TRUE) | vapply(strsplit(n, "/", fixed = TRUE), function(p) ".." %in% p, TRUE)
  if (any(bad)) message("REFUSED: ", paste(m$Name[bad], collapse = ", "))
  keep <- !bad & !endsWith(n, "/")
  if (length(patterns)) keep <- keep & Reduce(`|`, lapply(tolower(patterns), function(p) grepl(p, tolower(n), fixed = TRUE)))
  if (dir.exists(dest) && length(list.files(dest, all.files = TRUE, no.. = TRUE))) stop("destination folder must be new or empty: ", dest)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  utils::unzip(zip, files = m$Name[keep], exdir = dest)
  invisible(m$Name[keep])
}

wls <- function(y, X, w) { sw <- sqrt(w); qr.coef(qr(X * sw), y * sw) }
sgini <- function(x, w) {
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w); cx <- cumsum(x * w) / sum(x * w)
  1 - sum((cw - c(0, cw[-length(cw)])) * (cx + c(0, cx[-length(cx)])))
}
.wdi_json <- function(fname, iso, years) {
  d <- jsonlite::fromJSON(file.path(BUILDER_DIR, "data", "surveys", fname), simplifyVector = TRUE)[[2]]
  d <- d[d$countryiso3code == iso & !is.na(d$value), ]
  mean(d$value[match(as.character(years), d$date)])
}
s_exr <- function(iso, years) .wdi_json("wdi_PA.NUS.FCRF.json", iso, years)
s_cpi <- function(iso, years) .wdi_json("wdi_FP.CPI.TOTL.json", iso, years)
rd <- function(path) { if (!requireNamespace("haven", quietly = TRUE)) stop("package 'haven' is needed to read Stata files")
  as.data.frame(haven::zap_labels(haven::read_dta(path))) }
z0 <- function(x) { x[is.na(x)] <- 0; x }
rs0 <- function(df, cols) rowSums(sapply(cols, function(c) z0(df[[c]])), na.rm = TRUE)
pivot <- function(id, g, v) { m <- tapply(v, list(id, g), sum); m[is.na(m)] <- 0; d <- as.data.frame.matrix(m); d$.id <- rownames(m); d }
joinin <- function(a, b, by_a, by_b = ".id") { i <- match(as.character(a[[by_a]]), as.character(b[[by_b]])); a <- a[!is.na(i), ]; cbind(a, b[i[!is.na(i)], setdiff(names(b), by_b), drop = FALSE]) }
fillg <- function(df) { for (g in GROUPS) if (is.null(df[[g]])) df[[g]] <- 0; df }

EHCVM_POV <- c(BEN = 38.5, BFA = 41.4, CIV = 39.4, MLI = 42.1, NER = 40.8, SEN = 37.8, TGO = 45.5)

ehcvm_group <- function(c) {
  food <- c < 200
  hlthedu <- c %in% c(642, 643, 651) | (c >= 661 & c <= 692)
  housing <- c %in% c(202, 203, 204, 205, 206, 303, 304, 331, 332, 333, 334, 601, 602, 608, 609, 610, 611, 648, 649)
  durables <- (c >= 801 & c <= 843) | (c >= 612 & c <= 622) | (c >= 633 & c <= 636)
  ifelse(food, "g_food", ifelse(hlthedu, "g_hlthedu", ifelse(housing, "g_housing", ifelse(durables, "g_durables", "g_other"))))
}

load_ehcvm <- function(src, iso) {
  d <- file.path(src, iso); l <- tolower(iso)
  w <- rd(file.path(d, sprintf("ehcvm_welfare_%s2018.dta", l))); c <- rd(file.path(d, sprintf("ehcvm_conso_%s2018.dta", l)))
  g <- pivot(c$hhid, ehcvm_group(c$codpr), c$depan)
  df <- fillg(joinin(w, g, "hhid"))
  df$area <- ifelse(df$milieu == 1, "urban", "rural"); df$wta_hh <- df$hhweight; df$wta_pop <- df$hhweight * df$hhsize
  df$pc <- df$dtot / df$hhsize; df$welfare <- df$pcexp; df$poor <- as.numeric(df$pcexp < df$zref)
  ratio <- rowSums(df[GROUPS]) / df$dtot
  meta <- list(survey = "EHCVM 2018/19", year = 2018, years = c(2018, 2019),
               files = sprintf("ehcvm_welfare_%s2018.dta; ehcvm_conso_%s2018.dta (%s_2018_EHCVM_v0x_M_Stata.zip)", l, l, iso),
               notes = sprintf(paste0("Consumption: EHCVM harmonised aggregate; groups built from ehcvm_conso (codpr/depan, all modes ",
                       "incl. own-consumption, gifts, imputed rent, durable use value); sum(depan)/dtot median %.3f (festival meals/clothing ",
                       "152/521 included in conso items). Poverty: pcexp<zref (national line %s FCFA/person/yr, spatially+temporally deflated ",
                       "per-capita welfare); published national %s%%. Currency FCFA (XOF)."), stats::median(ratio),
                       format(pyround(df$zref[1]), big.mark = ","), EHCVM_POV[[iso]]))
  list(df = df, meta = meta)
}

load_mwi <- function(src) {
  df <- rd(file.path(src, "MWI", "MWI_2016_IHS-IV_v04_M_STATA14", "consumption_aggregate", "ihs4 consumption aggregate.dta"))
  r <- function(...) rs0(df, paste0("rexp_cat", c(...)))
  df$g_food <- r("011", "012", "021", "111"); df$g_hlthedu <- r("061", "062", "063", "101")
  df$g_housing <- r("041", "042", "044", "045"); df$g_durables <- r("051", "052", "053", "054", "055", "071", "091", "092")
  df$g_other <- r(sprintf("%02d", 1:12)) - rowSums(df[GROUPS[1:4]])
  df$area <- ifelse(df$urban == 1, "urban", "rural"); df$wta_hh <- df$hh_wgt; df$wta_pop <- df$hh_wgt * df$hhsize
  df$pc <- df$expagg / df$hhsize; df$welfare <- df$rexpaggpc; df$poor <- as.numeric(df$poor > 0)
  list(df = df, meta = list(survey = "IHS4 2016/17", year = 2016, years = c(2016, 2017),
       files = "consumption_aggregate/ihs4 consumption aggregate.dta (MWI_2016_IHS-IV_v04_M_STATA14.zip)",
       notes = paste0("IHS4 (Apr 2016-Apr 2017) chosen over IHS5 2019/20 as closer to the 2017 base year. Consumption: NSO/WB IHS4 aggregate, ",
               "components rexp_cat* (real, April 2016 prices). food=011+012+021+111; hlthedu=06+10; housing=041+042+044+045; ",
               "durables=05+071+091+092; other=rest. Frisch uses nominal expagg. Poverty: official 'poor' flag; published IHS4 51.5%. ",
               "Gini of rexpaggpc. Currency MWK.")))
}

load_tza <- function(src) {
  df <- rd(file.path(src, "TZA5", "consumption_real_y4.dta"))
  df$g_food <- rs0(df, c("foodIN", "foodOUT")); df$g_hlthedu <- rs0(df, c("health", "educa"))
  df$g_housing <- rs0(df, c("rent_exp", "nf_utilities")); df$g_durables <- z0(df$dur_exp)
  df$g_other <- rs0(df, c("nf_clothing", "nf_hhexpenses", "nf_transport", "nf_communic", "nf_recreat", "nf_other"))
  resid <- (df$expm - rowSums(df[GROUPS])) / df$expm
  df$area <- ifelse(df$urban == 2, "urban", "rural"); df$wta_hh <- df$hhweight; df$wta_pop <- df$hhweight * df$hhsize
  df$pc <- df$expm / df$hhsize
  lam <- s_cpi("TZA", c(2014, 2015)) / s_cpi("TZA", c(2017, 2018)); zline <- 49320 * lam
  df$poor <- as.numeric(df$expmR_pae < zline); df$welfare <- df$expmR_pae * df$adulteq / df$hhsize
  list(df = df, meta = list(survey = "NPS Wave 4 2014/15", year = 2014, years = c(2014, 2015),
       files = "consumption_real_y4.dta (NPS4 aggregate re-released with NPS5, TZA_2020_NPS-R5_v02_M_STATA14.zip)",
       notes = sprintf(paste0("NPS4 (Oct 2014-Nov 2015), NPS5-release revision of the aggregate (durable user cost, imputed rent). ",
               "Groups vs expm residual median %.4f. Poverty: HBS 2017/18 line 49,320 TZS/AE/28d deflated by CPI (%.3f) = %s applied ",
               "to expmR_pae (approximation). Currency TZS."), stats::median(resid), lam, format(pyround(zline), big.mark = ","))))
}

load_uga <- function(src) {
  b <- file.path(src, "UGA", "HH")
  p <- rd(file.path(src, "UGA", "pov2018_19.dta")); g1 <- rd(file.path(b, "GSEC1.dta"))
  B <- rd(file.path(b, "GSEC15B.dta")); C <- rd(file.path(b, "GSEC15C.dta")); D <- rd(file.path(b, "GSEC15D.dta"))
  B$v <- rs0(B, c("CEB07", "CEB09", "CEB11", "CEB013")) * 52; C$v <- rs0(C, c("CEC05", "CEC07", "CEC09")) * 12; D$v <- rs0(D, c("CED03", "CED04", "CED05"))
  B$g <- "g_food"
  gx <- function(X) ifelse(X$coicop_2 %in% c(6, 10), "g_hlthedu", ifelse(X$coicop_2 == 4, "g_housing", "g_other"))
  C$g <- gx(C); D$g <- gx(D)
  D$g[D$coicop_2 %in% c(5, 7, 8, 9)] <- "g_durables"; C$g[C$coicop_2 %in% c(1, 2, 11)] <- "g_food"
  allx <- rbind(B[c("hhid", "g", "v")], C[c("hhid", "g", "v")], D[c("hhid", "g", "v")])
  df <- fillg(joinin(p, pivot(allx$hhid, allx$g, allx$v), "hhid"))
  df$wgt <- g1$wgt[match(as.character(df$hhid), as.character(g1$hhid))]
  df <- df[!is.na(df$welfare) & !is.na(df$wgt), ]
  ratio <- rowSums(df[GROUPS]) / (df$nrrexp30 * 12)
  df$hhsize <- df$hsize; df$area <- ifelse(df$urban == 1, "urban", "rural"); df$wta_hh <- df$wgt; df$wta_pop <- df$wgt * df$hsize
  df$pc <- df$nrrexp30 * 12 / df$hsize
  df$poor <- as.numeric(df$welfare < df$spline); df$welfare <- df$cpexp30 / df$hsize
  list(df = df, meta = list(survey = "UNPS 2018/19", year = 2018, years = c(2018, 2019),
       files = "pov2018_19.dta; HH/GSEC1.dta; HH/GSEC15B/C/D.dta (UGA_2018_UNPS_v02_M_STATA14.zip)",
       notes = sprintf(paste0("UNPS 2018/19; the 5 groups are rebuilt from the COICOP-coded consumption modules (15B food x52; 15C ",
               "non-durables x12; 15D semi-durables/durables 12m). hlthedu=COICOP 06+10; housing=COICOP 04; durables=15D COICOP 05/07/08/09. ",
               "Rebuilt total / official nrrexp30*12 median %.3f. Poverty: welfare < spline (UBOS national line). Weights GSEC1 wgt. ",
               "Currency UGX."), stats::median(ratio))))
}

load_nga <- function(src) {
  df <- rd(file.path(src, "NGA", "Household", "totcons.dta"))
  fc <- c(names(df)[startsWith(names(df), "food_own") | startsWith(names(df), "food_purch")], "food_meals20")
  df$g_food <- rs0(df, fc); df$g_hlthedu <- rs0(df, c("edu29", "edu30", "health31", "health32"))
  df$g_housing <- rs0(df, c("rent33", "nonfood22", "nonfood23")); df$g_durables <- z0(df$nonfood26)
  df$g_other <- rs0(df, c("nonfood21", "nonfood24", "nonfood25", "nonfood27", "nonfood28"))
  resid <- rowSums(df[GROUPS]) / (df$totcons_pc * df$hhsize)
  df$area <- ifelse(df$sector == 1, "urban", "rural"); df$wta_hh <- df$wt_final; df$wta_pop <- df$popw
  df$pc <- df$totcons_pc; df$welfare <- df$totcons_adj; df$poor <- as.numeric(df$totcons_adj < 137430)
  list(df = df, meta = list(survey = "NLSS 2018/19", year = 2018, years = c(2018, 2019), files = "Household/totcons.dta (NGA_2018_LSS_v01_M_Stata.zip)",
       notes = sprintf(paste0("Nigeria Living Standards Survey 2018/19 (official aggregate and poverty line). durables=nonfood26 (proxy). ",
               "Sum of groups / (totcons_pc*hhsize) median %.4f. Poverty: totcons_adj < NGN 137,430 per capita/yr. Currency NGN."), stats::median(resid))))
}

load_eth <- function(src) {
  d <- file.path(src, "ETH")
  df <- rd(file.path(d, "cons_agg_w4.dta")); a <- rd(file.path(d, "sect7a_hh_w4.dta")); b <- rd(file.path(d, "sect7b_hh_w4.dta")); h <- rd(file.path(d, "sect3_hh_w4.dta"))
  a$v <- z0(a$s7q02) * 12; b$v <- z0(b$s7q04)
  agg <- function(id, v) tapply(v, as.character(id), sum)
  pick <- function(s) { x <- s[as.character(df$household_id)]; x[is.na(x)] <- 0; as.numeric(x) }
  df$rent <- pick(agg(a$household_id[a$item_cd_30day == 13], a$v[a$item_cd_30day == 13]))
  fi <- a$item_cd_30day %in% c(3, 7, 8, 9); df$fuel <- pick(agg(a$household_id[fi], a$v[fi]))
  di <- b$item_cd_12months %in% 5:8; df$dur <- pick(agg(b$household_id[di], b$v[di]))
  df$health <- pick(agg(h$household_id, z0(h$s3q18)))
  nf <- z0(df$nonfood_cons_ann)
  df$g_food <- z0(df$food_cons_ann) + z0(df$fafh_cons_ann); df$g_hlthedu <- z0(df$educ_cons_ann) + df$health
  df$g_housing <- z0(df$utilities_cons_ann) + df$rent + pmin(df$fuel, nf)
  df$g_durables <- pmin(df$dur, pmax(nf - pmin(df$fuel, nf), 0)); df$g_other <- pmax(nf - pmin(df$fuel, nf) - df$g_durables, 0)
  df <- df[df$hh_size > 0, ]
  df$hhsize <- df$hh_size; df$area <- ifelse(df$saq14 == 2, "urban", "rural"); df$wta_hh <- df$pw_w4; df$wta_pop <- df$pw_w4 * df$hh_size
  df$pc <- df$total_cons_ann / df$hh_size
  lam <- s_cpi("ETH", c(2018, 2019)) / s_cpi("ETH", c(2015, 2016)); zline <- 7184 * lam
  df$poor <- as.numeric(df$spat_totcons_aeq < zline); df$welfare <- df$spat_totcons_aeq * df$adulteq / df$hh_size
  list(df = df, meta = list(survey = "ESS Wave 4 2018/19", year = 2018, years = c(2018, 2019),
       files = "cons_agg_w4.dta; sect7a_hh_w4.dta; sect7b_hh_w4.dta; sect3_hh_w4.dta (ETH_2018_ESS_v04_M_Stata.zip)",
       notes = sprintf(paste0("ESS4; health (sect3) and rent (sect7a item 13) added, fuels and durables carved out of nonfood_cons_ann. ",
               "Poverty: HCES 2015/16 line 7,184 birr/AE/yr x CPI (%.3f) = %s on spat_totcons_aeq - APPROXIMATE. Currency ETB."),
               lam, format(pyround(zline), big.mark = ","))))
}

load_gha <- function(src) {
  d <- file.path(src, "GHA")
  a <- rd(file.path(d, "agg", "aggregated_expenditure.dta")); p <- rd(file.path(d, "agg", "percapita_expenditure.dta"))
  k <- rd(file.path(d, "GHA_2009_GSPS_v01_M_STATA8", "key_hhld_info.dta")); c <- rd(file.path(d, "agg", "consumption_expenditure.dta"))
  c <- c[!is.na(c$item_id), ]
  it <- tapply(c$s11c, list(as.character(c$hhno), c$item_id), sum); it[is.na(it)] <- 0
  sc <- function(ids) { cols <- intersect(as.character(ids), colnames(it)); if (length(cols)) rowSums(it[, cols, drop = FALSE]) else setNames(rep(0, nrow(it)), rownames(it)) }
  transfers <- sc(1:5); house_it <- sc(6:13)
  df <- a; i <- match(as.character(df$hhno), as.character(p$hhno)); df <- df[!is.na(i), ]; df$hhsize <- p$hhsize[i[!is.na(i)]]; df$adult_eq_hhsize <- p$adult_eq_hhsize[i[!is.na(i)]]
  j <- match(as.character(df$hhno), as.character(k$hhno)); df <- df[!is.na(j), ]; df$urbrur <- k$urbrur[j[!is.na(j)]]; df$hhweight3 <- k$hhweight3[j[!is.na(j)]]
  df$transfers <- z0(transfers[as.character(df$hhno)]); df$house_it <- z0(house_it[as.character(df$hhno)])
  m <- 12
  df$g_food <- (z0(df$food_exp) + z0(df$own_produce)) * m
  df$g_hlthedu <- z0(df$education_expenditure) + z0(df$health_expenses) * m
  df$g_housing <- (z0(df$dwelling_expenses) + z0(df$fuel_exp) + df$house_it) * m
  df$g_durables <- 0
  df$g_other <- pmax(rs0(df, c("children_exp", "elderly_exp", "maleAdults_exp", "femaleAdults_exp", "otherItems_exp")) - df$transfers - df$house_it, 0) * m
  df <- df[df$hhsize > 0 & !is.na(df$hhweight3), ]
  df$area <- ifelse(df$urbrur == 1, "urban", "rural"); df$wta_hh <- df$hhweight3; df$wta_pop <- df$hhweight3 * df$hhsize
  tot <- rowSums(df[GROUPS]); df$pc <- tot / df$hhsize
  lam <- s_cpi("GHA", c(2009, 2010)) / s_cpi("GHA", c(2005, 2006)); zline <- 370.89 * lam
  df$poor <- as.numeric(tot / df$adult_eq_hhsize < zline); df$welfare <- df$pc
  list(df = df, meta = list(survey = "GSPS Wave 1 2009/10", year = 2009, years = c(2009, 2010),
       files = "Consumption Aggregates_STATA8.zip (aggregated_expenditure.dta, percapita_expenditure.dta); key_hhld_info.dta (GHA_2009_GSPS_v01_M_STATA8.zip)",
       notes = sprintf(paste0("OLD SURVEY (2009/10): LOW CONFIDENCE. Researcher-built aggregate, no durables (group = 0). Poverty: GLSS5 line ",
               "GHS 370.89/AE/yr x CPI (%.3f) = %s - APPROXIMATE. Currency GHS."), lam, format(pyround(zline), big.mark = ","))))
}

estimate_survey <- function(df, meta, exrate) {
  for (g in GROUPS) df[[g]] <- pmax(z0(df[[g]]), 0)
  df$tot <- rowSums(df[GROUPS])
  df <- df[df$tot > 0 & df$hhsize > 0 & df$wta_hh > 0, ]
  rows <- list(); summ <- list()
  for (area in c("rural", "urban")) {
    s <- df[df$area == area, ]; w <- s$wta_hh
    X <- cbind(1, log(s$tot / s$hhsize), log(s$hhsize))
    eta <- c(); shr <- c()
    for (g in GROUPS) {
      y <- s[[g]] / s$tot; b <- wls(y, X, w)
      wbar <- sum(y * w) / sum(w); shr[g] <- wbar; eta[g] <- if (wbar > 0) 1 + b[2] / wbar else 1.0
    }
    agg <- sum(shr * eta)
    for (g in GROUPS) rows[[length(rows) + 1]] <- data.frame(area = area, group = substring(g, 3), budget_share = pyround(shr[[g]], 4),
      elasticity_raw = pyround(eta[[g]], 4), elasticity = pyround(eta[[g]] / agg, 4), survey = meta$survey, year = meta$year)
    wp <- s$wta_pop; pcusd <- sum(s$pc * wp) / sum(wp) / exrate
    ok <- !is.na(s$welfare) & s$welfare > 0
    summ[[area]] <- data.frame(area = area, households = pyround(sum(w)), population = pyround(sum(wp)), hhsize = pyround(sum(s$hhsize * w) / sum(w), 2),
      poverty_p0 = pyround(sum(s$poor * wp) / sum(wp), 4), gini = pyround(sgini(s$welfare[ok], wp[ok]), 4), pc_consumption_usd = pyround(pcusd, 1),
      frisch = pyround(-36 * pcusd^(-0.36), 3), obs = nrow(s), survey = meta$survey, year = meta$year)
  }
  ok <- !is.na(df$welfare) & df$welfare > 0
  list(par = do.call(rbind, rows), summ = do.call(rbind, summ),
       nat = c(p0 = sum(df$poor * df$wta_pop) / sum(df$wta_pop), gini = sgini(df$welfare[ok], df$wta_pop[ok])))
}

survey_checks <- function(par) {
  f <- character(0)
  for (i in seq_len(nrow(par))) { r <- par[i, ]
    if (r$group == "food" && !(r$budget_share >= 0.4 && r$budget_share <= 0.7)) f <- c(f, sprintf("%s food share %.3f outside 0.4-0.7", r$area, r$budget_share))
    if (r$group == "food" && !(r$elasticity > 0 && r$elasticity < 1)) f <- c(f, sprintf("%s food elasticity %.3f not in (0,1)", r$area, r$elasticity))
    if (r$group == "durables" && r$budget_share > 0 && r$elasticity <= 1) f <- c(f, sprintf("%s durables elasticity %.3f <= 1", r$area, r$elasticity))
    if (r$group == "durables" && r$budget_share == 0) f <- c(f, sprintf("%s durables not observed (elasticity undefined, set 1)", r$area))
    if (r$budget_share > 0 && r$elasticity <= 0) f <- c(f, sprintf("%s %s elasticity %.3f <= 0", r$area, r$group, r$elasticity)) }
  f
}

SURVEY_LOADERS <- c(setNames(lapply(names(EHCVM_POV), function(i) function(src) load_ehcvm(src, i)), names(EHCVM_POV)),
                    list(MWI = load_mwi, TZA = load_tza, UGA = load_uga, NGA = load_nga, ETH = load_eth, GHA = load_gha))
SURVEY_FLAGGED <- c(GHA = "FLAGGED (low confidence; outputs in data/surveys/flagged/, not for use without review)")

#' estimate the survey parameters of the given countries from extracted surveys in src (one folder per ISO3)
estimate_les <- function(src, isos = names(SURVEY_LOADERS), out = file.path(BUILDER_DIR, "data", "surveys")) {
  idxf <- file.path(out, "survey_index.csv")
  idx <- if (file.exists(idxf)) utils::read.csv(idxf, stringsAsFactors = FALSE, colClasses = "character") else
    data.frame(iso3 = character(0), survey = character(0), year = character(0), files_used = character(0), status = character(0), notes = character(0))
  for (iso in isos) {
    L <- SURVEY_LOADERS[[iso]](src); xr <- s_exr(iso, L$meta$years)
    e <- estimate_survey(L$df, L$meta, xr)
    od <- if (iso %in% names(SURVEY_FLAGGED)) file.path(out, "flagged") else out
    dir.create(od, showWarnings = FALSE, recursive = TRUE)
    utils::write.csv(e$par, file.path(od, sprintf("%s-les-parameters.csv", tolower(iso))), row.names = FALSE)
    utils::write.csv(e$summ, file.path(od, sprintf("%s-survey-summary.csv", tolower(iso))), row.names = FALSE)
    fl <- survey_checks(e$par)
    cat(sprintf("\n===== %s %s  exr=%.3f  national p0=%.4f gini=%.4f\n", iso, L$meta$survey, xr, e$nat[["p0"]], e$nat[["gini"]]))
    print(e$par[, 1:5], row.names = FALSE); print(e$summ[, 1:9], row.names = FALSE); cat("FLAGS:", paste(fl, collapse = "; "), "\n")
    note <- sprintf("%s Exchange rate %.4g LCU/US$ (WDI PA.NUS.FCRF, mean of %s). National p0 %.3f, Gini %.3f. Sanity flags: %s.",
                    L$meta$notes, xr, paste(L$meta$years, collapse = "/"), e$nat[["p0"]], e$nat[["gini"]], if (length(fl)) paste(fl, collapse = "; ") else "none")
    st <- if (iso %in% names(SURVEY_FLAGGED)) SURVEY_FLAGGED[[iso]] else "OK"
    idx <- idx[idx$iso3 != iso, ]
    idx <- rbind(idx, data.frame(iso3 = iso, survey = L$meta$survey, year = as.character(L$meta$year), files_used = L$meta$files, status = st, notes = note))
  }
  utils::write.csv(idx, idxf, row.names = FALSE)
  invisible(idx)
}
