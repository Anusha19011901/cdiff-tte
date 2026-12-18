# Analytic cohort: one row per eligible person with treatment, Section 3
# covariates and Section 2 follow-up. Plus the validation that guards it and
# the aggregate summary that is written out.

#' Counts frozen in protocol v1.0 Section 7 (feasibility results)
protocol_v1_counts <- function() {
  list(n_all = 11588, cdiff_all = 139, cdiff_ppi = 92, cdiff_h2ra = 47)
}

#' Join eligible people, covariates and follow-up into the analytic cohort
#'
#' @param eligible Data frame from [select_eligible()].
#' @param covariates Data frame from [build_covariates()].
#' @param followup Data frame from [build_followup()].
#' @return Data frame, one row per person (person level: kept in the targets
#'   store, never written to outputs/).
assemble_cohort <- function(eligible, covariates, followup) {
  base <- eligible[c("id", "index_date", "treatment", "age")]
  out <- merge(merge(base, covariates, by = "id", all.x = TRUE, sort = FALSE),
               followup, by = "id", all.x = TRUE, sort = FALSE)
  first <- c("id", "index_date", "treatment")
  out <- out[c(first, setdiff(names(out), first))]
  out <- out[order(out$index_date, out$id), ]
  rownames(out) <- NULL
  out
}

#' Validate the analytic cohort; stop the pipeline if any check fails
#'
#' People whose index date is the last day of data (31 Dec 2010) have no
#' follow-up days at all: the protocol (v1.0) keeps them, so by default they are
#' the one allowed exception to "end_of_followup > index_date", and their number
#' is reported. Set `allow_zero_at_end_of_data = FALSE` to make them fail.
#'
#' @param cohort Data frame from [assemble_cohort()].
#' @param expected List from [protocol_v1_counts()].
#' @param allow_zero_at_end_of_data Allow 0 days only when index = end of data.
#' @return Data frame of checks (check, passed, detail), if all pass.
validate_cohort <- function(cohort, expected = protocol_v1_counts(),
                            allow_zero_at_end_of_data = TRUE) {
  idx <- cohort$index_date
  after_index <- function(x) all(is.na(x) | x > idx)
  days <- as.numeric(cohort$end_of_followup - idx)
  zero_at_eod <- days == 0 & idx == study_dates()$end_of_data
  n_cdiff <- function(arm) sum(cohort$event_type == "cdiff" & (arm == "all" | cohort$treatment == arm))
  checks <- list(
    one_row_per_id = anyDuplicated(cohort$id) == 0 && !anyNA(cohort$id),
    treatment_is_ppi_or_h2ra = all(cohort$treatment %in% c("PPI", "H2RA")),
    lookback_window_ends_before_index = all(cohort$lookback_end < idx) &&
      all(cohort$lookback_start == idx - study_dates()$lookback),
    covariate_claims_before_index = all(is.na(cohort$last_covariate_date) | cohort$last_covariate_date < idx),
    chronic_flags_from_prior_year = all(cohort$chronic_flags_year < as.integer(format(idx, "%Y"))),
    no_c_diff_on_or_before_index = after_index(cohort$c_diff_date_raw),
    no_c_diff_inpatient_on_or_before_index = after_index(cohort$c_diff_inpatient_date),
    no_pneumonia_on_or_before_index = after_index(cohort$pneumonia_hosp_date),
    no_cataract_on_or_before_index = after_index(cohort$cataract_date),
    no_death_on_or_before_index = after_index(cohort$death_date),
    coverage_end_after_index = after_index(cohort$coverage_end_date),
    end_of_followup_after_index = all(days > 0 | (allow_zero_at_end_of_data & zero_at_eod)),
    end_of_followup_within_365_days = all(days <= study_dates()$followup),
    event_type_valid = all(cohort$event_type %in% c("cdiff", "death", "censored")),
    censor_reason_iff_censored = all(is.na(cohort$censor_reason) == (cohort$event_type != "censored")),
    cohort_size_matches_protocol = nrow(cohort) == expected$n_all,
    cdiff_all_matches_protocol = n_cdiff("all") == expected$cdiff_all,
    cdiff_ppi_matches_protocol = n_cdiff("PPI") == expected$cdiff_ppi,
    cdiff_h2ra_matches_protocol = n_cdiff("H2RA") == expected$cdiff_h2ra
  )
  detail <- c(end_of_followup_after_index = sprintf(
                "%d people indexed on the last day of data have 0 days%s", sum(zero_at_eod),
                if (allow_zero_at_end_of_data) " (allowed)" else ""),
              cohort_size_matches_protocol = sprintf("%d vs %d", nrow(cohort), expected$n_all),
              cdiff_all_matches_protocol = sprintf("%d vs %d", n_cdiff("all"), expected$cdiff_all),
              cdiff_ppi_matches_protocol = sprintf("%d vs %d", n_cdiff("PPI"), expected$cdiff_ppi),
              cdiff_h2ra_matches_protocol = sprintf("%d vs %d", n_cdiff("H2RA"), expected$cdiff_h2ra))
  res <- data.frame(check = names(checks), passed = unlist(checks),
                    detail = unname(ifelse(names(checks) %in% names(detail), detail[names(checks)], "")))
  rownames(res) <- NULL
  if (!all(res$passed)) {
    bad <- res[!res$passed, ]
    stop("Analytic cohort validation failed:\n",
         paste0("  - ", bad$check, ifelse(bad$detail == "", "", paste0(" (", bad$detail, ")")),
                collapse = "\n"),
         call. = FALSE)
  }
  res
}

#' Aggregate summary of the analytic cohort (no person-level rows)
#'
#' Missingness for every column, follow-up median and IQR, event types and
#' censoring reasons by arm, and secondary-outcome events observed within each
#' person's follow-up for that outcome.
#'
#' @param cohort Data frame from [assemble_cohort()].
#' @return Data frame: section, metric, arm, value.
cohort_summary <- function(cohort) {
  row <- function(section, metric, arm, value) {
    data.frame(section = section, metric = metric, arm = arm, value = as.numeric(value))
  }
  out <- NULL
  for (col in setdiff(names(cohort), "id")) {
    k <- sum(is.na(cohort[[col]]))
    out <- rbind(out,
      row("missingness", paste0(col, "_n_missing"), "all", k),
      row("missingness", paste0(col, "_pct_missing"), "all", round(100 * k / nrow(cohort), 2)))
  }
  fu <- data.frame(index_date = cohort$index_date, death_date = cohort$death_date,
                   coverage_end_date = cohort$coverage_end_date, end_of_data = cohort$end_of_data)
  cens <- censoring_date(fu)
  days <- as.numeric(cohort$end_of_followup - cohort$index_date)
  for (a in c("all", "PPI", "H2RA")) {
    s <- if (a == "all") rep(TRUE, nrow(cohort)) else cohort$treatment == a
    q <- stats::quantile(days[s], c(0.25, 0.5, 0.75), names = FALSE, type = 7)
    out <- rbind(out,
      row("cohort", "n_people", a, sum(s)),
      row("followup", "followup_days_median", a, q[2]),
      row("followup", "followup_days_q1", a, q[1]),
      row("followup", "followup_days_q3", a, q[3]),
      row("followup", "person_years", a, round(sum(days[s]) / 365.25, 1)),
      row("followup", "zero_followup_index_on_last_day_of_data", a,
          sum(s & days == 0 & cohort$index_date == study_dates()$end_of_data)))
    for (e in c("cdiff", "death", "censored")) {
      out <- rbind(out, row("event_type", e, a, sum(s & cohort$event_type == e)))
    }
    for (r in c("coverage", "hmo", "end_of_data", "day_365")) {
      out <- rbind(out, row("censor_reason", r, a, sum(s & cohort$censor_reason %in% r)))
    }
    for (o in c("c_diff_inpatient_date", "pneumonia_hosp_date", "cataract_date")) {
      x <- cohort[[o]]
      out <- rbind(out, row("secondary_outcome_events", sub("_date$", "", o), a,
                            sum(s & !is.na(x) & x <= cens)))
    }
  }
  rownames(out) <- NULL
  out
}

#' Write an aggregate table to CSV (for a `format = "file"` target)
write_output_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = FALSE)
  path
}
