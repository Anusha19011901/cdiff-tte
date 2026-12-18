# Feasibility counts for protocol Section 4.0. Every function here returns
# aggregate counts only; person-level data never leaves feasibility_counts().
# Cohort and follow-up logic lives in R/cohort.R and R/outcomes.R.

#' One row of the counts table
count_row <- function(section, metric, value, arm = "all", note = "") {
  data.frame(section = section, metric = metric, arm = arm,
             value = as.numeric(value), note = note)
}

#' J1 / J15: NDC match rates and days' supply anomalies
feas_ndc <- function(con, ndc_sample = NULL) {
  pde <- dplyr::tbl(con, "pde")
  tot <- dplyr::collect(dplyr::summarise(pde,
    rows = dplyr::n(), ndcs = dplyr::n_distinct(PROD_SRVC_ID),
    not_11_digits = sum(dplyr::if_else(regexp_matches(PROD_SRVC_ID, "^[0-9]{11}$"), 0L, 1L), na.rm = TRUE),
    ds_zero = sum(dplyr::if_else(DAYS_SUPLY_NUM == 0L, 1L, 0L), na.rm = TRUE),
    ds_missing = sum(dplyr::if_else(is.na(DAYS_SUPLY_NUM), 1L, 0L), na.rm = TRUE),
    ds_over_90 = sum(dplyr::if_else(DAYS_SUPLY_NUM > 90L, 1L, 0L), na.rm = TRUE)
  ))
  by_grp <- pde |>
    dplyr::inner_join(dplyr::tbl(con, "cl_ndc"), by = c(PROD_SRVC_ID = "code")) |>
    dplyr::group_by(grp) |>
    dplyr::summarise(rows = dplyr::n(), ndcs = dplyr::n_distinct(PROD_SRVC_ID)) |>
    dplyr::collect()
  list_sizes <- dplyr::tbl(con, "cl_ndc") |> dplyr::count(grp, name = "list_ndcs") |> dplyr::collect()
  by_grp <- merge(list_sizes, by_grp, all.x = TRUE)
  by_grp[is.na(by_grp)] <- 0

  out <- rbind(
    count_row("ndc", "pde_rows", tot$rows),
    count_row("ndc", "pde_distinct_ndcs", tot$ndcs),
    count_row("ndc", "pde_rows_ndc_not_11_digits", tot$not_11_digits),
    count_row("ndc", "pde_rows_days_supply_zero", tot$ds_zero, note = "J15: replaced by class median"),
    count_row("ndc", "pde_rows_days_supply_missing", tot$ds_missing),
    count_row("ndc", "pde_rows_days_supply_over_90", tot$ds_over_90, note = "J15: capped at 90")
  )
  for (i in seq_len(nrow(by_grp))) {
    g <- by_grp$grp[i]
    out <- rbind(out,
      count_row("ndc", paste0("pde_rows_on_list_", g), by_grp$rows[i]),
      count_row("ndc", paste0("pct_pde_rows_on_list_", g), round(100 * by_grp$rows[i] / tot$rows, 3)),
      count_row("ndc", paste0("list_ndcs_", g), by_grp$list_ndcs[i]),
      count_row("ndc", paste0("list_ndcs_seen_in_pde_", g), by_grp$ndcs[i])
    )
  }

  if (!is.null(ndc_sample)) {
    n <- nrow(ndc_sample)
    k <- sum(ndc_sample$status %in% c("ACTIVE", "OBSOLETE"))
    ci <- wilson_ci(k, n)
    out <- rbind(out,
      count_row("ndc", "sample_pde_rows", n, note = "random PDE rows looked up in RxNav ndcstatus"),
      count_row("ndc", "pct_sample_rows_mapping_to_rxnorm", round(100 * k / n, 1),
                note = sprintf("J1 any-ingredient rate; 95%% CI %.1f-%.1f; flag if < 50", 100 * ci[1], 100 * ci[2])),
      count_row("ndc", "j1_flag_under_50pct", as.integer(k / n < 0.5), note = "1 = stop and flag (J1)")
    )
    for (s in c("ACTIVE", "OBSOLETE", "ALIEN", "UNKNOWN", "ERROR")) {
      out <- rbind(out, count_row("ndc", paste0("sample_rows_status_", s), sum(ndc_sample$status == s)))
    }
  }
  out
}

#' J11: stored ICD-9 format, and claims with no start date
feas_code_format <- function(con) {
  f <- dx_long(con) |>
    dplyr::group_by(source) |>
    dplyr::summarise(
      codes = dplyr::n(),
      with_dot = sum(dplyr::if_else(regexp_matches(code, "\\."), 1L, 0L), na.rm = TRUE),
      len3 = sum(dplyr::if_else(nchar(code) == 3L, 1L, 0L), na.rm = TRUE),
      len4 = sum(dplyr::if_else(nchar(code) == 4L, 1L, 0L), na.rm = TRUE),
      len5 = sum(dplyr::if_else(nchar(code) == 5L, 1L, 0L), na.rm = TRUE),
      v_codes = sum(dplyr::if_else(regexp_matches(code, "^V"), 1L, 0L), na.rm = TRUE),
      e_codes = sum(dplyr::if_else(regexp_matches(code, "^E"), 1L, 0L), na.rm = TRUE),
      other_format = sum(dplyr::if_else(regexp_matches(code, "^[0-9VE][0-9]{2,4}$"), 0L, 1L), na.rm = TRUE),
      exact_00845 = sum(dplyr::if_else(code == "00845", 1L, 0L), na.rm = TRUE),
      starts_0084 = sum(dplyr::if_else(regexp_matches(code, "^0084"), 1L, 0L), na.rm = TRUE)
    ) |>
    dplyr::collect()
  out <- NULL
  for (i in seq_len(nrow(f))) {
    for (m in setdiff(names(f), "source")) {
      out <- rbind(out, count_row("code_format", paste0(f$source[i], "_dx_", m), f[[m]][i]))
    }
  }
  for (t in names(dx_columns())) {
    n <- dplyr::tbl(con, t) |> dplyr::filter(is.na(CLM_FROM_DT)) |> dplyr::count() |> dplyr::pull(n)
    out <- rbind(out, count_row("code_format", paste0(t, "_claims_missing_from_dt"), n,
                                note = "undated claims are ignored by date rules"))
  }
  out
}

#' J5 / J6: birth-date disagreements, death dates, claims after death
feas_birth_death <- function(con) {
  b <- bene_all(con) |>
    dplyr::group_by(id) |>
    dplyr::summarise(n_files = dplyr::n(), n_birth = dplyr::n_distinct(birth)) |>
    dplyr::summarise(
      people_in_2plus_files = sum(dplyr::if_else(n_files >= 2L, 1L, 0L), na.rm = TRUE),
      people_birth_disagree = sum(dplyr::if_else(n_birth > 1L, 1L, 0L), na.rm = TRUE)
    ) |>
    dplyr::collect()
  deaths <- death_dates(con)
  dd <- deaths |>
    dplyr::summarise(people_with_death = dplyr::n(),
                     death_date_disagree = sum(dplyr::if_else(n_death_dates > 1L, 1L, 0L), na.rm = TRUE)) |>
    dplyr::collect()
  after <- function(t, date_col) {
    dplyr::tbl(con, t) |>
      dplyr::select(id = DESYNPUF_ID, dt = !!rlang::sym(date_col)) |>
      dplyr::inner_join(deaths, by = "id") |>
      dplyr::filter(dt > death) |>
      dplyr::summarise(rows = dplyr::n(), people = dplyr::n_distinct(id)) |>
      dplyr::collect()
  }
  out <- rbind(
    count_row("birth_death", "people_in_2plus_bene_files", b$people_in_2plus_files),
    count_row("birth_death", "people_birth_date_disagrees_across_files", b$people_birth_disagree, note = "J5: 2008 value used"),
    count_row("birth_death", "people_with_death_date", dd$people_with_death),
    count_row("birth_death", "people_death_date_disagrees_across_files", dd$death_date_disagree, note = "J6: earliest used")
  )
  for (t in c("inpatient", "outpatient", "carrier", "pde")) {
    a <- after(t, if (t == "pde") "SRVC_DT" else "CLM_FROM_DT")
    out <- rbind(out,
      count_row("birth_death", paste0(t, "_rows_dated_after_death"), a$rows, note = "J6"),
      count_row("birth_death", paste0(t, "_people_with_rows_after_death"), a$people, note = "J6"))
  }
  out
}

#' Outcome, censoring and follow-up counts in the eligible cohort
#'
#' @param elig Eligible rows of [build_candidates()] output.
#' @param fu Follow-up from [build_followup()] for the same people.
feas_outcomes <- function(elig, fu) {
  cohort <- merge(elig, fu, by = "id", sort = FALSE)
  cens <- censoring_date(cohort)
  observed <- function(x) !is.na(x) & x <= cens
  fu_days <- as.numeric(cens - cohort$index_date)
  admin_end <- pmin(cohort$index_date + study_dates()$followup, study_dates()$end_of_data)
  other_end <- pmin(admin_end, cohort$death_date, na.rm = TRUE)
  cens_cov <- !is.na(cohort$cov_end) & cohort$cov_end < other_end
  which_rule <- function(col) cens_cov & !is.na(cohort[[col]]) & cohort[[col]] == cohort$cov_end
  cdiff <- cohort$event_type == "cdiff"

  out <- NULL
  for (a in c("all", "ppi", "h2ra")) {
    s <- if (a == "all") rep(TRUE, nrow(cohort)) else cohort$arm == a
    s09 <- s & format(cohort$index_date, "%Y") == "2009"
    out <- rbind(out,
      count_row("outcomes", "eligible_people", sum(s), a),
      count_row("outcomes", "index_fill_is_ppi_antibiotic_combo", sum(s & cohort$combo == 1L), a,
                note = "e.g. H. pylori pack on index date"),
      count_row("outcomes", "median_follow_up_days", stats::median(fu_days[s]), a),
      count_row("outcomes", "cdiff_events_any_field", sum(s & cdiff), a,
                note = "primary outcome; need >= 50 overall (J17)"),
      count_row("outcomes", "cdiff_events_inpatient_only", sum(s & observed(cohort$c_diff_inpatient_date)), a, note = "S4"),
      count_row("outcomes", "cdiff_events_2009_index_only", sum(s09 & cdiff), a, note = "S6"),
      count_row("outcomes", "pneumonia_hosp_events", sum(s & observed(cohort$pneumonia_hosp_date)), a, note = "J17 fallback"),
      count_row("outcomes", "cataract_events", sum(s & observed(cohort$cataract_date)), a, note = "negative control"),
      count_row("outcomes", "deaths_during_follow_up", sum(s & observed(cohort$death_date)), a, note = "competing event"),
      count_row("coverage", "censored_by_coverage_any", sum(s & cens_cov), a, note = "J4/J19 end before day 365, death, data end"),
      count_row("coverage", "censored_by_j4_abd_months", sum(s & which_rule("j4_end")), a, note = "J4"),
      count_row("coverage", "censored_by_j19_hmo", sum(s & which_rule("j19_end")), a, note = "J19"),
      count_row("coverage", "censored_by_missing_bene_record", sum(s & which_rule("missing_end")), a,
                note = "no beneficiary record for a follow-up year"),
      count_row("coverage", "people_with_any_j4_date", sum(s & !is.na(cohort$j4_end)), a, note = "J4 affected"),
      count_row("coverage", "people_with_any_j19_date", sum(s & !is.na(cohort$j19_end)), a, note = "J19 affected")
    )
  }
  out
}

#' All feasibility counts for protocol Section 4.0
#'
#' Uses the same cohort and follow-up functions as the analytic cohort
#' (R/cohort.R, R/outcomes.R), so the two can't drift apart.
#'
#' @param db_path DuckDB file from [load_raw()].
#' @param codelist_dir Folder with code-list CSVs.
#' @param ndc_sample Optional output of [ndc_sample_status()].
#' @return Data frame of aggregate counts: section, metric, arm, value, note.
feasibility_counts <- function(db_path, codelist_dir = "inst/codelists", ndc_sample = NULL) {
  with_synpuf(db_path, codelist_dir, function(con, cl) {
    cand <- build_candidates(con, cl)
    flow <- cohort_flow(cand)
    elig <- cand[flow$eligible, , drop = FALSE]

    # J4/J19 inconsistent records among those otherwise eligible (excluded at step 10)
    pre10 <- flow$flow$metric == "9_alive_at_index" & flow$flow$arm == "all"
    inconsistent <- count_row("coverage", "excluded_inconsistent_coverage_record",
      flow$flow$value[pre10] - sum(flow$eligible), note = "J4/J19: coverage ends on or before index")

    rbind(
      feas_ndc(con, ndc_sample),
      feas_code_format(con),
      feas_birth_death(con),
      flow$flow,
      inconsistent,
      feas_outcomes(elig, build_followup(con, cl, elig))
    )
  })
}

#' Write feasibility counts to CSV
#'
#' @param counts Data frame from [feasibility_counts()].
#' @param path Output CSV path.
#' @return `path` (for a `format = "file"` target).
write_feasibility <- function(counts, path = "outputs/feasibility_counts.csv") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(counts, path, row.names = FALSE)
  path
}
