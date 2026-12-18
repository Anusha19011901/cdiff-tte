# Follow-up, protocol v1.0 Section 2: from index + 1 day until the earliest of
# C. diff, death, loss of coverage / HMO (J4, J19, J21), 31 Dec 2010 (J14) or
# day 365.

#' First qualifying event date in (index, index + 365] for each person (lazy)
#'
#' @param events Lazy table with `id`, `dt`.
#' @param base Lazy table with `id`, `index_date`.
#' @param name Name of the output date column.
first_event_after_index <- function(events, base, name) {
  base |>
    dplyr::select(id, index_date) |>
    dplyr::inner_join(events, by = "id") |>
    dplyr::filter(dt > index_date, dt <= index_date + !!study_dates()$followup) |>
    dplyr::group_by(id) |>
    dplyr::summarise(!!name := min(dt, na.rm = TRUE))
}

#' Outcome event dates from the claims (one collected query)
#'
#' c_diff_date_raw: first ICD-9 00845 within 365 days, any field, any claim type
#'   (J9-J11). Raw: it may fall after censoring. Whether it counts is decided by
#'   event_type, the source of truth (C7).
#' c_diff_inpatient_date: same, inpatient claims only (S4).
#' pneumonia_hosp_date: ICD-9 480-486 as inpatient principal diagnosis (J17).
#' cataract_date: ICD-9 366 any field (negative control).
#'
#' @param con DuckDB connection from [with_synpuf()].
#' @param cl Code lists.
#' @param cohort Data frame with `id`, `index_date`.
#' @return Data frame: id plus the four event dates (NA if none within 365 days).
outcome_event_dates <- function(con, cl, cohort) {
  duckdb::duckdb_register(con, "fu_base", data.frame(id = cohort$id, index_date = cohort$index_date))
  on.exit(duckdb::duckdb_unregister(con, "fu_base"), add = TRUE)
  base <- dplyr::tbl(con, "fu_base")
  cdiff <- icd9_codes(cl, "cdiff")
  ev <- list(
    first_event_after_index(dx_events(con, cdiff), base, "c_diff_date_raw"),
    first_event_after_index(dx_events(con, cdiff, "inpatient"), base, "c_diff_inpatient_date"),
    first_event_after_index(dx_events(con, icd9_codes(cl, "pneumonia"), "inpatient", principal_only = TRUE),
                            base, "pneumonia_hosp_date"),
    first_event_after_index(dx_events(con, icd9_codes(cl, "cataract")), base, "cataract_date")
  )
  out <- Reduce(function(x, y) dplyr::left_join(x, y, by = "id"), ev, dplyr::select(base, id))
  dplyr::collect(out)
}

#' End of follow-up for any outcome other than the event itself
#'
#' Earliest of death, coverage end (J4/J19/J21), end of data and day 365.
#' Used for secondary outcomes (S4, fallback, negative control), whose own
#' event dates replace C. diff.
#'
#' @param fu Data frame with index_date, death_date, coverage_end_date, end_of_data.
censoring_date <- function(fu) {
  pmin(fu$death_date, fu$coverage_end_date, fu$end_of_data,
       fu$index_date + study_dates()$followup, na.rm = TRUE)
}

#' Follow-up columns for the primary outcome
#'
#' event_type: "cdiff" if C. diff is the first thing to happen, "death" if
#' death is, else "censored". Ties on the same day: C. diff beats death, and
#' both beat censoring (the event was observed on that day).
#' censor_reason (censored only), in this order on ties: "coverage" (J4/J21),
#' "hmo" (J19), "end_of_data", "day_365".
#'
#' @param cohort Data frame from [select_eligible()].
#' @param events Data frame from [outcome_event_dates()].
#' @return Data frame: id and the follow-up columns.
derive_followup <- function(cohort, events) {
  fu <- merge(cohort[c("id", "index_date", "death", "j4_end", "j19_end", "missing_end", "cov_end")],
              events, by = "id", all.x = TRUE, sort = FALSE)
  fu$death_date <- fu$death
  fu$coverage_end_date <- fu$cov_end
  fu$end_of_data <- study_dates()$end_of_data
  day_365 <- fu$index_date + study_dates()$followup
  fu$end_of_followup <- pmin(fu$c_diff_date_raw, censoring_date(fu), na.rm = TRUE)

  at_end <- function(x) !is.na(x) & x == fu$end_of_followup
  fu$event_type <- ifelse(at_end(fu$c_diff_date_raw), "cdiff",
                   ifelse(at_end(fu$death_date), "death", "censored"))
  is_cov <- at_end(fu$cov_end) & (at_end(fu$j4_end) | at_end(fu$missing_end))
  is_hmo <- at_end(fu$cov_end) & at_end(fu$j19_end)
  fu$censor_reason <- ifelse(fu$event_type != "censored", NA_character_,
                      ifelse(is_cov, "coverage",
                      ifelse(is_hmo, "hmo",
                      ifelse(at_end(fu$end_of_data), "end_of_data",
                      ifelse(at_end(day_365), "day_365", NA_character_)))))
  fu[c("id", "c_diff_date_raw", "c_diff_inpatient_date", "pneumonia_hosp_date", "cataract_date",
       "death_date", "coverage_end_date", "end_of_data", "end_of_followup",
       "event_type", "censor_reason")]
}

#' Follow-up for the eligible cohort, from the database (one step)
#'
#' @param con DuckDB connection from [with_synpuf()].
#' @param cl Code lists.
#' @param cohort Data frame from [select_eligible()].
build_followup <- function(con, cl, cohort) {
  derive_followup(cohort, outcome_event_dates(con, cl, cohort))
}

#' Pipeline wrapper: follow-up from the database file
followup_db <- function(db_path, codelist_dir, cohort) {
  with_synpuf(db_path, codelist_dir, function(con, cl) build_followup(con, cl, cohort))
}
