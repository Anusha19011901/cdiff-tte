#' Look up one NDC's RxNorm status with the NLM RxNav API
#'
#' @param ndc An 11-digit NDC.
#' @return One of "ACTIVE", "OBSOLETE", "ALIEN", "UNKNOWN" (RxNav ndcstatus),
#'   or "ERROR" if the request failed three times.
rxnav_ndc_status <- function(ndc) {
  url <- sprintf("https://rxnav.nlm.nih.gov/REST/ndcstatus.json?ndc=%s", ndc)
  for (i in 1:3) {
    Sys.sleep(0.08) # stay well under RxNav's 20 requests/second
    res <- tryCatch(jsonlite::fromJSON(url), error = function(e) NULL)
    if (!is.null(res)) return(res$ndcStatus$status %||% "UNKNOWN")
    Sys.sleep(2 * i)
  }
  "ERROR"
}

#' RxNorm status for a random sample of PDE rows
#'
#' Checking all ~270k distinct NDCs would take hours, so the share of PDE rows
#' whose NDC maps to an RxNorm drug (and so to an ingredient) is estimated from
#' a reproducible random sample of rows. Returns NDCs and statuses only, never
#' beneficiary IDs.
#'
#' @param db_path DuckDB file.
#' @param n_rows Rows to sample.
#' @param seed Sampling seed (DuckDB `REPEATABLE`).
#' @param fetch Function NDC -> status; swap for a stub in tests.
#' @return Data frame: one row per sampled PDE row, columns `ndc`, `status`.
ndc_sample_status <- function(db_path, n_rows = 2000, seed = 2026,
                              fetch = rxnav_ndc_status) {
  con <- DBI::dbConnect(duckdb::duckdb(), db_path, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  rows <- DBI::dbGetQuery(con, sprintf(
    "SELECT PROD_SRVC_ID AS ndc FROM pde USING SAMPLE reservoir(%d ROWS) REPEATABLE (%d)",
    as.integer(n_rows), as.integer(seed)
  ))
  ndcs <- unique(rows$ndc)
  status <- vapply(ndcs, fetch, character(1))
  data.frame(ndc = rows$ndc, status = unname(status[rows$ndc]))
}

#' Wilson 95% confidence interval for a proportion
#'
#' @param x Successes.
#' @param n Trials.
#' @return Numeric vector c(lower, upper).
wilson_ci <- function(x, n) {
  z <- stats::qnorm(0.975)
  p <- x / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(centre - half, centre + half)
}
