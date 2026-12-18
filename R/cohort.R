# Eligibility for the analytic cohort, protocol v1.0 Section 2 (rules in 2.1).
# Each rule_*() returns a lazy table keyed by `id`; build_candidates() joins
# them to the index fills and collects once. eligibility_steps() then applies
# the rules in protocol order.

#' Index fill per person: first PPI or H2RA fill in 2009-2010 (lazy)
#'
#' Time zero (Section 2), J12 (first fill only, one index per person),
#' J23 (combination products such as H. pylori packs count as PPI).
#'
#' @param con DuckDB connection with code lists registered.
#' @param combo NDCs on both the acid-suppression and antibiotic lists.
#' @return Lazy table: id, index_date, n_ppi, n_h2ra, combo, arm
#'   ("ppi", "h2ra" or "both").
index_fills <- function(con, combo = character(0)) {
  d <- study_dates()
  acid <- drug_fills(con, c("ppi", "h2ra"))
  idx <- acid |>
    dplyr::filter(dt >= !!d$index_start, dt <= !!d$index_end) |>
    dplyr::group_by(id) |>
    dplyr::summarise(index_date = min(dt, na.rm = TRUE))
  acid |>
    dplyr::inner_join(idx, by = "id") |>
    dplyr::filter(dt == index_date) |>
    dplyr::group_by(id, index_date) |>
    dplyr::summarise(
      n_ppi = sum(dplyr::if_else(grp == "ppi", 1L, 0L), na.rm = TRUE),
      n_h2ra = sum(dplyr::if_else(grp == "h2ra", 1L, 0L), na.rm = TRUE),
      combo = max(dplyr::if_else(ndc %in% !!c(combo, "__none__"), 1L, 0L), na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(arm = dplyr::case_when(n_ppi > 0L & n_h2ra > 0L ~ "both",
                                         n_ppi > 0L ~ "ppi", TRUE ~ "h2ra"))
}

#' Age at index in whole years, from the 2008 birth date (eligibility (a), J5)
rule_age <- function(con, idx) {
  birth08 <- bene_all(con) |> dplyr::filter(yr == 2008L) |> dplyr::select(id, birth)
  idx |>
    dplyr::select(id, index_date) |>
    dplyr::inner_join(birth08, by = "id") |>
    dplyr::transmute(id, age = year(index_date) - year(birth) -
                       dplyr::if_else(strftime(index_date, "%m%d") < strftime(birth, "%m%d"), 1L, 0L))
}

#' Coverage and HMO months in the calendar year before index (eligibility (b), J2, J3)
rule_prev_year_enrollment <- function(con, idx) {
  prev <- bene_all(con) |>
    dplyr::select(id, prev_yr = yr, prev_a = a, prev_b = b, prev_d = d, prev_hmo = hmo)
  idx |>
    dplyr::transmute(id, prev_yr = year(index_date) - 1L) |>
    dplyr::inner_join(prev, by = c("id", "prev_yr"))
}

#' Any PPI or H2RA fill in the 365 days before index (eligibility (c), J1)
rule_washout <- function(con, idx) {
  in_lookback(drug_fills(con, c("ppi", "h2ra")), idx) |> dplyr::mutate(prior_acid = 1L)
}

#' Any C. diff code in the 365 days before index or on the index date
#' (eligibility (e), J9, J10, J11, J22)
rule_prior_cdiff <- function(con, idx, cdiff_prefixes) {
  in_lookback(dx_events(con, cdiff_prefixes), idx, include_index = TRUE) |>
    dplyr::mutate(prior_cdiff = 1L)
}

#' Any oral vancomycin fill in the 365 days before index (eligibility (h), J18)
rule_prior_vanc <- function(con, idx) {
  in_lookback(drug_fills(con, "oral_vancomycin"), idx) |> dplyr::mutate(prior_vanc = 1L)
}

#' Death date, earliest across yearly files (eligibility (f), J6)
rule_death <- function(con) {
  dplyr::select(death_dates(con), id, death)
}

#' Coverage-end dates during follow-up (J4, J19, J21; lazy)
#'
#' For each follow-up year (index year to 2010, stopping at the year of death):
#' J4  m = min(Part A, B, D months) < 12, not the year of death -> end of month m;
#' J19 h = HMO months > 0 -> end of month 12 - h (fee-for-service months first);
#' J21 no beneficiary record for the year -> 31 Dec of the year before.
#' Month 0 means 31 Dec of the year before. The earliest date of each kind is kept.
#'
#' Needs the `fu_years` table registered by [with_synpuf()].
#' @return Lazy table: id, j4_end, j19_end, missing_end.
coverage_end <- function(con, idx) {
  bene <- bene_all(con) |> dplyr::select(id, yr, a, b, d, hmo)
  idx |>
    dplyr::select(id, index_date) |>
    dplyr::left_join(rule_death(con), by = "id") |>
    dplyr::cross_join(dplyr::tbl(con, "fu_years")) |>
    dplyr::filter(yr >= year(index_date), is.na(death) | yr <= year(death)) |>
    dplyr::left_join(bene, by = c("id", "yr")) |>
    dplyr::mutate(
      m = least(a, b, d),
      j4_end = dplyr::case_when(
        !is.na(m) & m < 12L & (is.na(death) | year(death) != yr) ~
          dplyr::if_else(m == 0L, make_date(yr, 1L, 1L) - 1L, last_day(make_date(yr, m, 1L)))
      ),
      j19_end = dplyr::case_when(
        !is.na(hmo) & hmo > 0L ~
          dplyr::if_else(hmo >= 12L, make_date(yr, 1L, 1L) - 1L, last_day(make_date(yr, 12L - hmo, 1L)))
      ),
      missing_end = dplyr::case_when(is.na(a) ~ make_date(yr, 1L, 1L) - 1L)
    ) |>
    dplyr::group_by(id) |>
    dplyr::summarise(j4_end = min(j4_end, na.rm = TRUE), j19_end = min(j19_end, na.rm = TRUE),
                     missing_end = min(missing_end, na.rm = TRUE))
}

#' Candidate cohort: everyone with a 2009-2010 PPI/H2RA fill, with rule flags
#'
#' Applies no exclusions. Collected once at the end.
#'
#' @param con DuckDB connection from [with_synpuf()].
#' @param cl Code lists from [register_codelists()].
#' @return Person-level data frame (never written out): id, index_date, arm,
#'   combo, age, prev_*, prior_acid, prior_cdiff, prior_vanc, death,
#'   j4_end, j19_end, missing_end, cov_end.
build_candidates <- function(con, cl) {
  idx <- index_fills(con, combo_ndcs(cl))
  idx |>
    dplyr::left_join(rule_age(con, idx), by = "id") |>
    dplyr::left_join(rule_prev_year_enrollment(con, idx), by = "id") |>
    dplyr::left_join(rule_washout(con, idx), by = "id") |>
    dplyr::left_join(rule_prior_cdiff(con, idx, icd9_codes(cl, "cdiff")), by = "id") |>
    dplyr::left_join(rule_prior_vanc(con, idx), by = "id") |>
    dplyr::left_join(rule_death(con), by = "id") |>
    dplyr::left_join(coverage_end(con, idx), by = "id") |>
    dplyr::mutate(cov_end = least(j4_end, j19_end, missing_end)) |>
    dplyr::collect()
}

#' Eligibility steps in protocol order (TRUE = passes this rule)
#'
#' @param cand Data frame from [build_candidates()].
#' @return Named list of logical vectors, one per step.
eligibility_steps <- function(cand) {
  flag <- function(x) !is.na(x) & x == 1L
  list(
    "1_first_ppi_h2ra_fill_2009_2010"  = rep(TRUE, nrow(cand)),                       # time zero, J12
    "2_not_both_classes_on_index"      = cand$arm != "both",                           # (d)
    "3_age_65_plus"                    = !is.na(cand$age) & cand$age >= 65,            # (a), J5
    "4_prev_year_A_B_D_12_months"      = !is.na(cand$prev_a) & cand$prev_a == 12 &     # (b), J2
                                         cand$prev_b == 12 & cand$prev_d == 12,
    "5_prev_year_hmo_0_months"         = !is.na(cand$prev_hmo) & cand$prev_hmo == 0,   # (b), J3
    "6_no_ppi_h2ra_fill_365d_before"   = !flag(cand$prior_acid),                       # (c), J1
    "7_no_cdiff_365d_before_or_index"  = !flag(cand$prior_cdiff),                      # (e), J9
    "8_no_oral_vancomycin_365d_before" = !flag(cand$prior_vanc),                       # (h), J18
    "9_alive_at_index"                 = is.na(cand$death) | cand$death > cand$index_date, # (f), J6
    "10_consistent_coverage_record"    = is.na(cand$cov_end) | cand$cov_end > cand$index_date # (g), J4/J19/J21
  )
}

#' Sequential cohort flow (Section 4.1 step 1)
#'
#' @param cand Data frame from [build_candidates()].
#' @return List: `flow` (long counts, by arm) and `eligible` (logical vector).
cohort_flow <- function(cand) {
  steps <- eligibility_steps(cand)
  keep <- rep(TRUE, nrow(cand))
  flow <- NULL
  for (s in names(steps)) {
    keep <- keep & steps[[s]]
    for (a in c("all", "ppi", "h2ra", "both")) {
      sel <- if (a == "all") keep else keep & cand$arm == a
      flow <- rbind(flow, count_row("cohort_flow", s, sum(sel), arm = a,
                                    note = "remaining after this step"))
    }
  }
  list(flow = flow, eligible = keep)
}

#' Cohort flow as a wide table for outputs/cohort_flow.csv
#'
#' @param cand Data frame from [build_candidates()].
#' @return Data frame: step, n_all, n_ppi, n_h2ra, n_both_classes, excluded_all.
cohort_flow_table <- function(cand) {
  f <- cohort_flow(cand)$flow
  w <- stats::reshape(f[c("metric", "arm", "value")], idvar = "metric", timevar = "arm",
                      direction = "wide")
  out <- data.frame(step = w$metric, n_all = w$value.all, n_ppi = w$value.ppi,
                    n_h2ra = w$value.h2ra, n_both_classes = w$value.both)
  out$excluded_all <- c(0, -diff(out$n_all))
  rownames(out) <- NULL
  out
}

#' Eligible people only, with the columns later steps need
#'
#' @param cand Data frame from [build_candidates()].
#' @return Data frame: one row per eligible person.
select_eligible <- function(cand) {
  e <- cand[cohort_flow(cand)$eligible, , drop = FALSE]
  e$treatment <- toupper(e$arm)
  e[c("id", "index_date", "treatment", "arm", "combo", "age", "death",
      "j4_end", "j19_end", "missing_end", "cov_end")]
}

#' Pipeline wrapper: candidates from the database file
cohort_candidates <- function(db_path, codelist_dir) {
  with_synpuf(db_path, codelist_dir, build_candidates)
}
