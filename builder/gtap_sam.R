# GTAP 11b (2017) SAM of one region -> SDGSIM/MAMS "raw" SAM (US$ million, 2017). R port of builder/gtap_sam.py.
# Source: <GTAP>/gtapsam/GSAM.csv (GTAP-SAM, 47-region aggregation, 65 sectors); read-only.
# Account treatment: a_<i> -> a-<s>; d_/m_<i> -> c-<s>; Land, NatRes -> f-land; UnSkLab -> f-labn; SkLab -> f-labsk;
# Capital -> f-capprv; tssd_/tssm_ (sales taxes, re-routed through the commodity column) -> tax-com; tee_ -> tax-exp;
# tmm_ -> tax-imp; tprd_, tfe_ -> tax-act; tinc_ -> tax-dir (paid by households); ww_, otp_/wtp_/atp_ -> row;
# REGHOUS removed; PRIV -> HH; GOVT -> gov; SAVINV -> INV and savings. Depreciation is paid to and saved by households.
# A SAM is a named numeric vector, names "row|col".

GTAP_DIR <- Sys.getenv("SDGSIM_GTAP", "D:/EDIP/Data/MRIO/GTAP")

AGG <- data.frame(stringsAsFactors = FALSE, matrix(ncol = 4, byrow = TRUE, c(
  "cere", "cereals (paddy, wheat, other grains)", "agr", "pdr wht gro",
  "vegf", "vegetables, fruit, nuts, roots", "agr", "v_f",
  "ocrp", "oil seeds, sugar crops, fibres, other crops", "agr", "osd c_b pfb ocr",
  "lvst", "livestock and animal products", "agr", "ctl oap rmk wol",
  "frst", "forestry", "agr", "frs",
  "fish", "fishing", "agr", "fsh",
  "ogas", "coal, crude oil and gas", "min", "coa oil gas",
  "omin", "other mining", "min", "oxt",
  "food", "food, beverages and tobacco", "man", "cmt omt vol mil pcr sgr ofd b_t",
  "text", "textiles, apparel, leather", "man", "tex wap lea",
  "wood", "wood, paper and printing", "man", "lum ppp",
  "petr", "petroleum and coal products", "man", "p_c",
  "chem", "chemicals, pharmaceuticals, rubber and plastics", "man", "chm bph rpp",
  "metl", "minerals and metals", "man", "nmm i_s nfm fmp",
  "mach", "machinery, equipment and vehicles", "man", "ele eeq ome mvh otn",
  "omnf", "other manufacturing", "man", "omf",
  "elec", "electricity and gas distribution", "util", "ely gdt",
  "watr", "water supply", "util", "wtr",
  "cons", "construction", "cons", "cns",
  "trad", "trade", "ser", "trd",
  "hotl", "accommodation and food services", "ser", "afs",
  "tran", "transport and storage", "ser", "otp wtp atp whs",
  "comm", "communication", "ser", "cmn",
  "finc", "finance and insurance", "ser", "ofi ins",
  "real", "real estate and dwellings", "ser", "rsa dwe",
  "busi", "business services", "ser", "obs",
  "osrv", "other services (incl. recreation)", "ser", "ros",
  "admn", "public administration and defence", "gov", "osg",
  "educ", "education", "gov", "edu",
  "heal", "health and social work", "gov", "hht")))
names(AGG) <- c("code", "desc", "class", "gtap")
G2S <- unlist(lapply(seq_len(nrow(AGG)), function(i) { g <- strsplit(AGG$gtap[i], " ")[[1]]; setNames(rep(AGG$code[i], length(g)), g) }))
SDESC <- setNames(AGG$desc, AGG$code)
SCLASS <- setNames(AGG$class, AGG$code)

#' GTAP-SAM (all regions), cached as RDS in builder/cache
load_gsam <- function(cache = file.path(BUILDER_DIR, "cache")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  p <- file.path(cache, "gsam.rds")
  if (!file.exists(p)) {
    g <- utils::read.csv(file.path(GTAP_DIR, "gtapsam", "GSAM.csv"), stringsAsFactors = FALSE)
    names(g) <- c("r", "c", "reg", "v")
    saveRDS(g, p)
  }
  readRDS(p)
}

#' GTAP-SAM account -> raw SDGSIM account (vectorised)
mapacc <- function(x) {
  s3 <- function(k) G2S[substring(x, k)]
  out <- rep(NA_character_, length(x))
  set <- function(cond, val) { i <- is.na(out) & cond; out[i] <<- if (length(val) > 1) val[i] else val }
  set(startsWith(x, "a_"), paste0("a-", s3(3)))
  set(startsWith(x, "d_") | startsWith(x, "m_"), paste0("c-", s3(3)))
  set(x %in% c("Land", "NatRes"), "f-land"); set(x == "UnSkLab", "f-labn"); set(x == "SkLab", "f-labsk"); set(x == "Capital", "f-capprv")
  set(startsWith(x, "tmm_"), "tax-imp"); set(startsWith(x, "tee_"), "tax-exp")
  set(startsWith(x, "tprd_") | startsWith(x, "tfe_"), "tax-act"); set(startsWith(x, "tinc_"), "tax-dir")
  set(grepl("^(ww|otp|wtp|atp)_", x), "row")
  set(x == "PRIV", "HH"); set(x == "GOVT", "gov"); set(x == "SAVINV", "SAVINV"); set(x == "REGHOUS", "REGHOUS")
  set(startsWith(x, "tssd_") | startsWith(x, "tssm_"), paste0("SALESTAX:", s3(6)))
  if (anyNA(out)) stop("unknown GTAP account(s): ", paste(unique(x[is.na(out)]), collapse = ", "))
  out
}

# ---- small helpers for SAMs as named vectors "row|col"
sam_key <- function(r, c) paste(r, c, sep = "|")
sam_rows <- function(N) sub("[|].*$", "", names(N))
sam_cols <- function(N) sub("^[^|]*[|]", "", names(N))
sam_add <- function(N, r, c, v) { x <- c(N, setNames(as.numeric(v), sam_key(r, c))); a <- tapply(x, factor(names(x), unique(names(x))), sum); setNames(as.numeric(a), names(a)) }
sam_drop <- function(N, keep) N[keep]
sam_get <- function(N, r, c) { v <- N[sam_key(r, c)]; ifelse(is.na(v), 0, v) }
sam_totals <- function(N) {
  rt <- tapply(N, sam_rows(N), sum); ct <- tapply(N, sam_cols(N), sum)
  a <- union(names(rt), names(ct))
  list(acc = a, rt = setNames(ifelse(is.na(rt[a]), 0, rt[a]), a), ct = setNames(ifelse(is.na(ct[a]), 0, ct[a]), a))
}
imbalance <- function(N) { t <- sam_totals(N); d <- t$rt - t$ct; d[abs(d) > 1e-6] }

#' raw SAM of GTAP region reg: list(N = named vector "row|col" (US$ mn), info)
raw_sam <- function(reg, g = NULL) {
  if (is.null(g)) g <- load_gsam()
  k <- g[g$reg == reg, ]
  if (!nrow(k)) stop("GTAP region not found: ", reg)
  ua <- unique(c(k$r, k$c)); ma <- setNames(mapacc(ua), ua)
  r <- unname(ma[k$r]); c <- unname(ma[k$c]); v <- as.numeric(k$v)
  info <- list()
  # sales taxes: the user pays the tax to the commodity, the commodity pays tax-com
  st_r <- startsWith(r, "SALESTAX:"); st_c <- startsWith(c, "SALESTAX:")
  com <- paste0("c-", sub("^SALESTAX:", "", r))
  rr <- c(r[!st_r & !st_c], com[st_r], rep("tax-com", sum(st_r)), r[st_c & !st_r])
  cc <- c(c[!st_r & !st_c], c[st_r], com[st_r], rep("tax-com", sum(st_c & !st_r)))
  vv <- c(v[!st_r & !st_c], v[st_r], v[st_r], v[st_c & !st_r])
  N <- sam_add(numeric(0), rr, cc, vv)
  R <- sam_rows(N); C <- sam_cols(N)
  # factor columns: whole factor income to households; households pay tax-dir and save the depreciation
  tinc <- sum(N[R == "tax-dir"]); dep <- sum(N[R == "SAVINV" & startsWith(C, "f-")])
  mv <- startsWith(C, "f-") & R %in% c("tax-dir", "REGHOUS", "SAVINV")
  N <- sam_add(N[!mv], c(rep("HH", sum(mv)), "tax-dir"), c(C[mv], "HH"), c(N[mv], tinc))
  info$income_tax <- tinc; info$depreciation <- dep
  # REGHOUS: tax receipts go to gov; all other REGHOUS cells are removed
  R <- sam_rows(N); C <- sam_cols(N)
  mv <- R == "REGHOUS" & startsWith(C, "tax-")
  N <- sam_add(N[!mv], rep("gov", sum(mv)), C[mv], N[mv])
  R <- sam_rows(N); C <- sam_cols(N)
  N <- N[!(R == "REGHOUS" | C == "REGHOUS")]
  # foreign savings (SAVINV row, row column)
  rowsav <- sum(sam_get(N, "SAVINV", "row")); N <- N[names(N) != "SAVINV|row"]
  # investment demand: SAVINV column -> INV
  R <- sam_rows(N); C <- sam_cols(N)
  mv <- C == "SAVINV" & R != "SAVINV"
  N <- sam_add(N[!mv & C != "SAVINV"], R[mv], rep("INV", sum(mv)), N[mv])
  R <- sam_rows(N); C <- sam_cols(N)
  N <- N[R != C]
  info$rowsav <- rowsav
  # savings of households and government = income - spending
  t <- sam_totals(N)
  hh_sav <- t$rt[["HH"]] - t$ct[["HH"]]; gov_sav <- t$rt[["gov"]] - t$ct[["gov"]]
  N <- sam_add(N, c("SAV", "SAV", "SAV", "INV"), c("HH", "gov", "row", "SAV"), c(hh_sav, gov_sav, rowsav, hh_sav + gov_sav + rowsav))
  t <- sam_totals(N); info$inv_gap <- t$rt[["INV"]] - t$ct[["INV"]]
  list(N = N[abs(N) > 0], info = info)
}

#' drops cells below rel * (sum of |cells|) and empty accounts, then restores exact balance by the weighted
#' least-squares adjustment x_ij = x0_ij + |x0_ij| (l_i - l_j) (Laplacian system, minimum-norm solution)
clean_and_balance <- function(N, rel = 2e-6, keep = character(0)) {
  tot <- sum(abs(N)); thr <- rel * tot
  N <- N[abs(N) >= thr | names(N) %in% keep]
  R <- sam_rows(N); C <- sam_cols(N)
  acc <- sort(unique(c(R, C))); n <- length(acc)
  i <- match(R, acc); j <- match(C, acc)
  for (it in 1:5) {
    t <- sam_totals(N); d <- t$rt[acc] - t$ct[acc]
    if (max(abs(d)) < 1e-9 * tot) break
    w <- abs(N); o <- i != j
    L <- matrix(0, n, n)
    for (k in which(o)) { L[i[k], i[k]] <- L[i[k], i[k]] + w[k]; L[j[k], j[k]] <- L[j[k], j[k]] + w[k]
                          L[i[k], j[k]] <- L[i[k], j[k]] - w[k]; L[j[k], i[k]] <- L[j[k], i[k]] - w[k] }
    # minimum-norm least squares (as numpy lstsq): pseudo-inverse via SVD
    s <- svd(L); dd <- s$d; dd <- ifelse(dd > max(dd) * n * .Machine$double.eps, 1 / dd, 0)
    lam <- as.vector(s$v %*% (dd * crossprod(s$u, -d)))
    N <- N + abs(N) * (lam[i] - lam[j])
  }
  N
}

#' rounding as Python's round(x, d): correctly rounded decimal of the exact binary value (C printf), not R's round()
pyround <- function(x, d = 0) { r <- as.numeric(sprintf(paste0("%.", d, "f"), x)); r[r == 0] <- 0; r }
