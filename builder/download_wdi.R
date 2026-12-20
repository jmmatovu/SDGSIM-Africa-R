# Bulk download of World Bank WDI indicators for all builder countries (one API call per indicator; R port of
# download_wdi.py). Indicators: builder/data/wdi/indicators.txt. Output: builder/data/wdi/wdi_long.csv
# (iso3, indicator_code, year, value) and download_log.txt.   Run: Rscript -e 'source("builder/builder.R"); download_wdi()'
download_wdi <- function(codes = readLines(file.path(BUILDER_DIR, "data", "wdi", "indicators.txt")), out = file.path(BUILDER_DIR, "data", "wdi")) {
  isos <- paste(COUNTRIES$iso, collapse = ";")
  fetch <- function(code) {
    url <- sprintf("https://api.worldbank.org/v2/country/%s/indicator/%s?format=json&per_page=20000&date=1990:2025", isos, code)
    for (i in 1:4) {
      r <- tryCatch({
        con <- url(url, headers = c(`User-Agent` = "R (data-download-script)")); on.exit(close(con), add = TRUE)
        j <- jsonlite::fromJSON(paste(readLines(con, warn = FALSE), collapse = ""), simplifyVector = TRUE)
        if (length(j) < 2 || is.null(j[[2]])) data.frame() else {
          d <- j[[2]]; d <- d[!is.na(d$value), ]
          data.frame(iso3 = d$countryiso3code, indicator_code = code, year = as.integer(d$date), value = as.numeric(d$value), stringsAsFactors = FALSE)
        }
      }, error = function(e) NULL)
      if (!is.null(r)) return(r)
      Sys.sleep(3 * i)
    }
    stop("failed")
  }
  rows <- list(); log <- character(0)
  for (c in codes) {
    r <- tryCatch(fetch(c), error = function(e) e)
    if (inherits(r, "error")) { log <- c(log, sprintf("%s: 0 values ERROR %s", c, conditionMessage(r))) }
    else { rows[[c]] <- r; log <- c(log, sprintf("%s: %d values", c, nrow(r))) }
    cat(log[length(log)], "\n")
  }
  df <- do.call(rbind, rows)
  utils::write.csv(df, file.path(out, "wdi_long.csv"), row.names = FALSE)
  writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M"), log), file.path(out, "download_log.txt"))
  cat("done", nrow(df), "values,", length(unique(df$iso3)), "countries\n")
  invisible(df)
}
