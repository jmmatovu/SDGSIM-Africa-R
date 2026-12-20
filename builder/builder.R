# Loads the dataset builder (R port of SDGSIM-Africa/builder). source("builder/builder.R") from the project folder.
# Inputs (read-only): GTAP 11b (SDGSIM_GTAP, default D:/EDIP/Data/MRIO/GTAP: gtapsam/GSAM.csv, default/ESBD|ESBV|INCP|SUBP.csv),
# builder/data/wdi/wdi_long.csv (download_wdi.R), builder/data/surveys/<iso>-*.csv (surveys.R), builder/data/sl_labels.txt.
BUILDER_DIR <- local({
  d <- Sys.getenv("SDGSIM_BUILDER", "")
  if (nzchar(d)) d else if (file.exists("builder/builder.R")) normalizePath("builder", winslash = "/") else normalizePath(".", winslash = "/")
})
# GTAP code, ISO3, country folder
COUNTRIES <- data.frame(stringsAsFactors = FALSE, matrix(ncol = 3, byrow = TRUE, c(
  "egy", "EGY", "Egypt", "mar", "MAR", "Morocco", "tun", "TUN", "Tunisia", "dza", "DZA", "Algeria",
  "ben", "BEN", "Benin", "bfa", "BFA", "BurkinaFaso", "cmr", "CMR", "Cameroon", "civ", "CIV", "CotedIvoire",
  "gha", "GHA", "Ghana", "gin", "GIN", "Guinea", "mli", "MLI", "Mali", "ner", "NER", "Niger",
  "nga", "NGA", "Nigeria", "sen", "SEN", "Senegal", "tgo", "TGO", "Togo",
  "caf", "CAF", "CentralAfricanRep", "tcd", "TCD", "Chad", "cog", "COG", "Congo", "cod", "COD", "DRCongo",
  "gnq", "GNQ", "EquatorialGuinea", "gab", "GAB", "Gabon",
  "com", "COM", "Comoros", "eth", "ETH", "Ethiopia", "ken", "KEN", "Kenya", "uga", "UGA", "Uganda",
  "rwa", "RWA", "Rwanda", "mdg", "MDG", "Madagascar", "mwi", "MWI", "Malawi", "mus", "MUS", "Mauritius",
  "moz", "MOZ", "Mozambique", "sdn", "SDN", "Sudan", "tza", "TZA", "Tanzania", "zmb", "ZMB", "Zambia",
  "zwe", "ZWE", "Zimbabwe",
  "bwa", "BWA", "Botswana", "swz", "SWZ", "Eswatini", "nam", "NAM", "Namibia", "zaf", "ZAF", "SouthAfrica")))
names(COUNTRIES) <- c("g", "iso", "name")
for (f in c("gtap_sam.R", "wbwriter.R", "build_country.R", "workbooks.R", "download_wdi.R", "surveys.R"))
  sys.source(file.path(BUILDER_DIR, f), envir = globalenv())
