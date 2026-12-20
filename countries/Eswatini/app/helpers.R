# Helpers of the app: workbook browser, job launcher, small formatting functions

#' list of the input workbooks of a country (general data first)
workbook_files <- function(c) {
  d <- datadir(c)
  fs <- list.files(d, pattern = "\\.xlsx$", ignore.case = TRUE)
  fs <- fs[!startsWith(fs, "~$")]
  fs <- fs[order(ifelse(grepl("general", fs), 0, ifelse(grepl("sdg", fs), 1, 2)))]
  file.path(d, fs)
}

#' sheet of a workbook as a character data frame (all cells, header-less)
sheet_df <- function(path, sheet) {
  x <- suppressMessages(readxl::read_excel(path, sheet = sheet, col_names = FALSE, col_types = "text", .name_repair = "minimal"))
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (ncol(x)) names(x) <- make.unique(c(LETTERS, paste0(rep(LETTERS, each = 26), LETTERS))[seq_len(ncol(x))])
  x[is.na(x)] <- ""
  x
}

#' SAM as a square matrix (rows = receiving account, columns = paying account)
sam_matrix <- function(c) {
  s <- sam(c)
  acc <- unique(c(s$row, s$col))
  m <- matrix(0, length(acc), length(acc), dimnames = list(acc, acc))
  m[cbind(match(s$row, acc), match(s$col, acc))] <- s$value
  d <- as.data.frame(m, check.names = FALSE)
  d <- cbind(account = acc, d, `row total` = rowSums(m))
  rbind(d, cbind(data.frame(account = "column total"), as.data.frame(t(colSums(m)), check.names = FALSE), data.frame(`row total` = sum(m), check.names = FALSE)))
}

#' start a background job (separate Rscript process); returns the job file
start_job <- function(job) {
  jf <- file.path(JOBDIR, sprintf("job-%s-%s.json", job$kind, format(Sys.time(), "%Y%m%d%H%M%OS3")))
  writeLines(jsonlite::toJSON(job, auto_unbox = TRUE, null = "null"), jf)
  rs <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  system2(rs, c(shQuote(file.path(APPDIR, "job.R")), shQuote(ROOT), shQuote(jf)), wait = FALSE, stdout = paste0(jf, ".out"), stderr = paste0(jf, ".err"))
  jf
}
job_status <- function(jf) {
  sf <- paste0(jf, ".status.json")
  if (is.null(jf) || !file.exists(sf)) return(list(state = "STARTING", message = "starting ...", frac = 0, log = list()))
  tryCatch(jsonlite::fromJSON(sf, simplifyVector = FALSE), error = function(e) list(state = "RUNNING", message = "...", frac = 0, log = list()))
}

fmtn <- function(x, d = 2) formatC(x, format = "f", digits = d, big.mark = ",")
dt <- function(d, pageLength = 25, ...) DT::datatable(d, rownames = FALSE, filter = "top", extensions = "Buttons",
                                                       options = list(pageLength = pageLength, scrollX = TRUE, dom = "Bfrtip", buttons = c("copy", "csv", "excel")), ...)
num_cols <- function(d, digits = 3) { for (n in names(d)) if (is.numeric(d[[n]]) && !is.integer(d[[n]])) d[[n]] <- round(d[[n]], digits); d }
#' markdown file as HTML (commonmark, a shiny dependency) or as plain text
md_file <- function(f) {
  if (!file.exists(f)) return(NULL)
  x <- readLines(f, warn = FALSE, encoding = "UTF-8")
  if (requireNamespace("commonmark", quietly = TRUE)) HTML(commonmark::markdown_html(paste(x, collapse = "\n"), extensions = TRUE)) else tags$pre(paste(x, collapse = "\n"))
}
