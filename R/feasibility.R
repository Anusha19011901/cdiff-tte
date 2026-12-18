# Feasibility counts for protocol Section 4.0. Every function here returns
# aggregate counts only; person-level data never leaves feasibility_counts().

#' Diagnosis columns per claim table (protocol J10: every diagnosis field)
dx_columns <- function() {
  list(
    inpatient  = c(paste0("ICD9_DGNS_CD_", 1:10), "ADMTNG_ICD9_DGNS_CD"),
    outpatient = c(paste0("ICD9_DGNS_CD_", 1:10), "ADMTNG_ICD9_DGNS_CD"),
    carrier    = c(paste0("ICD9_DGNS_CD_", 1:8), paste0("LINE_ICD9_DGNS_CD_", 1:13))
  )
}

#' All diagnosis codes as a long lazy table: id, from_dt, source, field, code
#'
#' @param con DuckDB connection.
#' @param tables Claim tables to include.
dx_long <- function(con, tables = names(dx_columns())) {
  cols <- dx_columns()
  parts <- lapply(tables, function(t) {
    dplyr::tbl(con, t) |>
      dplyr::select(id = DESYNPUF_ID, from_dt = CLM_FROM_DT, dplyr::all_of(cols[[t]])) |>
      tidyr::pivot_longer(dplyr::all_of(cols[[t]]), names_to = "field", values_to = "code") |>
      dplyr::filter(!is.na(code)) |>
      dplyr::mutate(source = !!t)
  })
  Reduce(dplyr::union_all, parts)
}

#' Dated diagnosis events matching ICD-9 prefixes (lazy, one row per claim date)
#'
#' @param con DuckDB connection.
#' @param prefixes ICD-9 prefixes (protocol J11).
#' @param tables Claim tables to search.
#' @param principal_only Keep only inpatient principal diagnosis (ICD9_DGNS_CD_1).
dx_events <- function(con, prefixes, tables = names(dx_columns()), principal_only = FALSE) {
  rx <- icd9_prefix_regex(prefixes)
  ev <- dx_long(con, tables) |>
    dplyr::filter(regexp_matches(code, !!rx), !is.na(from_dt))
  if (principal_only) ev <- dplyr::filter(ev, field == "ICD9_DGNS_CD_1")
  dplyr::distinct(ev, id, from_dt)
}

#' One row of the counts table
count_row <- function(section, metric, value, arm = "all", note = "") {
  data.frame(section = section, metric = metric, arm = arm,
             value = as.numeric(value), note = note)
}

#' Register code lists in DuckDB as `cl_ndc` (code, grp) and return them
#'
#' @param con DuckDB connection (read-only is fine).
#' @param codelist_dir Folder with the code-list CSVs.
#' @return List with `ndc` and `icd9` data frames.
register_codelists <- function(con, codelist_dir) {
  ndc <- do.call(rbind, lapply(
    file.path(codelist_dir, c("ndc_acid_suppression.csv", "ndc_antibiotics.csv",
                              "ndc_oral_vancomycin.csv")),
    read_codelist
  ))
  duckdb::duckdb_register(con, "cl_ndc", data.frame(code = ndc$code, grp = ndc$group))
  list(ndc = ndc, icd9 = read_codelist(file.path(codelist_dir, "icd9_diagnoses.csv")))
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

#' Beneficiary rows from all three years (lazy)
bene_all <- function(con) {
  one <- function(y) {
    dplyr::tbl(con, paste0("bene_", y)) |>
      dplyr::transmute(id = DESYNPUF_ID, yr = !!as.integer(y), birth = BENE_BIRTH_DT,
                       death = BENE_DEATH_DT, a = BENE_HI_CVRAGE_TOT_MONS,
                       b = BENE_SMI_CVRAGE_TOT_MONS, d = PLAN_CVRG_MOS_NUM,
                       hmo = BENE_HMO_CVRAGE_TOT_MONS)
  }
  dplyr::union_all(dplyr::union_all(one(2008), one(2009)), one(2010))
}

#' Earliest death date per person (protocol J6, lazy)
death_dates <- function(con) {
  bene_all(con) |>
    dplyr::filter(!is.na(death)) |>
    dplyr::group_by(id) |>
    dplyr::summarise(death = min(death, na.rm = TRUE), n_death_dates = dplyr::n_distinct(death))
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

#' Build the candidate cohort (one row per person with a 2009-2010 PPI/H2RA fill)
#'
#' Applies no exclusions: returns the flags needed for the cohort flow, the
#' coverage-end dates (J4, J19) and follow-up end. Collected at the end.
#'
#' @param con DuckDB connection with `cl_ndc` registered.
#' @param cdiff_prefixes ICD-9 prefixes for C. diff.
#' @param hp_pack_ndcs NDCs on both the acid-suppression and antibiotic lists.
#' @return A data frame (person level; never written out).
build_candidates <- function(con, cdiff_prefixes, hp_pack_ndcs) {
  cl <- dplyr::tbl(con, "cl_ndc")
  pde <- dplyr::tbl(con, "pde") |> dplyr::select(id = DESYNPUF_ID, dt = SRVC_DT, ndc = PROD_SRVC_ID)
  acid <- pde |> dplyr::inner_join(dplyr::filter(cl, grp %in% c("ppi", "h2ra")), by = c(ndc = "code"))
  vanc <- pde |> dplyr::inner_join(dplyr::filter(cl, grp == "oral_vancomycin"), by = c(ndc = "code"))

  idx <- acid |>
    dplyr::filter(dt >= as.Date("2009-01-01"), dt <= as.Date("2010-12-31")) |>
    dplyr::group_by(id) |>
    dplyr::summarise(index_date = min(dt, na.rm = TRUE))

  arm <- acid |>
    dplyr::inner_join(idx, by = "id") |>
    dplyr::filter(dt == index_date) |>
    dplyr::group_by(id, index_date) |>
    dplyr::summarise(
      n_ppi = sum(dplyr::if_else(grp == "ppi", 1L, 0L), na.rm = TRUE),
      n_h2ra = sum(dplyr::if_else(grp == "h2ra", 1L, 0L), na.rm = TRUE),
      hp_pack = max(dplyr::if_else(ndc %in% !!c(hp_pack_ndcs, "__none__"), 1L, 0L), na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(arm = dplyr::case_when(n_ppi > 0L & n_h2ra > 0L ~ "both",
                                         n_ppi > 0L ~ "ppi", TRUE ~ "h2ra"))

  in_lookback <- function(events, include_index = FALSE) {
    x <- events |>
      dplyr::inner_join(idx, by = "id") |>
      dplyr::filter(dt >= index_date - 365L)
    x <- if (include_index) dplyr::filter(x, dt <= index_date) else dplyr::filter(x, dt < index_date)
    dplyr::distinct(x, id)
  }
  prior_acid <- in_lookback(acid) |> dplyr::mutate(prior_acid = 1L)
  prior_vanc <- in_lookback(vanc) |> dplyr::mutate(prior_vanc = 1L)
  prior_cdiff <- in_lookback(dplyr::rename(dx_events(con, cdiff_prefixes), dt = from_dt),
                             include_index = TRUE) |>
    dplyr::mutate(prior_cdiff = 1L)

  bene <- bene_all(con)
  birth08 <- bene |> dplyr::filter(yr == 2008L) |> dplyr::select(id, birth)
  prev <- bene |> dplyr::select(id, prev_yr = yr, prev_a = a, prev_b = b, prev_d = d, prev_hmo = hmo)
  deaths <- dplyr::select(death_dates(con), id, death)

  # Coverage end in follow-up years (J4, J19); a missing beneficiary record
  # for a follow-up year counts as coverage ending at the end of the year before.
  duckdb::duckdb_register(con, "fu_years", data.frame(yr = 2009:2010))
  cov <- idx |>
    dplyr::left_join(deaths, by = "id") |>
    dplyr::cross_join(dplyr::tbl(con, "fu_years")) |>
    dplyr::filter(yr >= year(index_date), is.na(death) | yr <= year(death)) |>
    dplyr::left_join(dplyr::select(bene, id, yr, a, b, d, hmo), by = c("id", "yr")) |>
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

  arm |>
    dplyr::left_join(birth08, by = "id") |>
    dplyr::mutate(age = year(index_date) - year(birth) -
                    dplyr::if_else(strftime(index_date, "%m%d") < strftime(birth, "%m%d"), 1L, 0L),
                  prev_yr = year(index_date) - 1L) |>
    dplyr::left_join(prev, by = c("id", "prev_yr")) |>
    dplyr::left_join(prior_acid, by = "id") |>
    dplyr::left_join(prior_cdiff, by = "id") |>
    dplyr::left_join(prior_vanc, by = "id") |>
    dplyr::left_join(deaths, by = "id") |>
    dplyr::left_join(cov, by = "id") |>
    dplyr::mutate(
      cov_end = least(j4_end, j19_end, missing_end),
      fu_end = least(index_date + 365L, death, cov_end, as.Date("2010-12-31"))
    ) |>
    dplyr::collect()
}

#' Sequential cohort flow (protocol Section 4.1 step 1)
#'
#' @param cand Data frame from [build_candidates()].
#' @return List: `flow` (counts) and `eligible` (logical vector for `cand`).
cohort_flow <- function(cand) {
  z <- function(x) !is.na(x) & x == 1L
  steps <- list(
    "1_first_ppi_h2ra_fill_2009_2010" = rep(TRUE, nrow(cand)),
    "2_not_both_classes_on_index"     = cand$arm != "both",
    "3_age_65_plus"                   = !is.na(cand$age) & cand$age >= 65,
    "4_prev_year_A_B_D_12_months"     = !is.na(cand$prev_a) & cand$prev_a == 12 &
                                        cand$prev_b == 12 & cand$prev_d == 12,
    "5_prev_year_hmo_0_months"        = !is.na(cand$prev_hmo) & cand$prev_hmo == 0,
    "6_no_ppi_h2ra_fill_365d_before"  = !z(cand$prior_acid),
    "7_no_cdiff_365d_before_or_index" = !z(cand$prior_cdiff),
    "8_no_oral_vancomycin_365d_before" = !z(cand$prior_vanc),
    "9_alive_at_index"                = is.na(cand$death) | cand$death > cand$index_date,
    "10_consistent_coverage_record"   = is.na(cand$cov_end) | cand$cov_end > cand$index_date
  )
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

#' Outcome, censoring and follow-up counts in the eligible cohort
feas_outcomes <- function(con, cohort, icd9) {
  duckdb::duckdb_register(con, "feas_cohort",
                          cohort[c("id", "arm", "index_date", "fu_end")])
  coh <- dplyr::tbl(con, "feas_cohort")
  first_event <- function(events, name) {
    coh |>
      dplyr::inner_join(events, by = "id") |>
      dplyr::filter(from_dt > index_date, from_dt <= fu_end) |>
      dplyr::group_by(id) |>
      dplyr::summarise(!!name := min(from_dt, na.rm = TRUE)) |>
      dplyr::collect()
  }
  codes <- function(g) icd9$code[icd9$group == g]
  ev <- list(
    cdiff          = first_event(dx_events(con, codes("cdiff")), "cdiff"),
    cdiff_inpatient = first_event(dx_events(con, codes("cdiff"), "inpatient"), "cdiff_inpatient"),
    pneumonia_hosp = first_event(dx_events(con, codes("pneumonia"), "inpatient", principal_only = TRUE), "pneumonia_hosp"),
    cataract       = first_event(dx_events(con, codes("cataract")), "cataract")
  )
  duckdb::duckdb_unregister(con, "feas_cohort")
  for (e in names(ev)) cohort[[e]] <- !is.na(match(cohort$id, ev[[e]]$id))

  fu_days <- as.numeric(cohort$fu_end - cohort$index_date)
  admin_end <- pmin(cohort$index_date + 365, as.Date("2010-12-31"))
  other_end <- pmin(admin_end, cohort$death, na.rm = TRUE)
  cens_cov <- !is.na(cohort$cov_end) & cohort$cov_end < other_end
  which_rule <- function(col) cens_cov & !is.na(cohort[[col]]) & cohort[[col]] == cohort$cov_end
  died_fu <- !is.na(cohort$death) & cohort$death <= cohort$fu_end

  out <- NULL
  for (a in c("all", "ppi", "h2ra")) {
    s <- if (a == "all") rep(TRUE, nrow(cohort)) else cohort$arm == a
    s09 <- s & format(cohort$index_date, "%Y") == "2009"
    out <- rbind(out,
      count_row("outcomes", "eligible_people", sum(s), a),
      count_row("outcomes", "index_fill_is_ppi_antibiotic_combo", sum(s & cohort$hp_pack == 1L), a,
                note = "e.g. H. pylori pack on index date"),
      count_row("outcomes", "median_follow_up_days", stats::median(fu_days[s]), a),
      count_row("outcomes", "cdiff_events_any_field", sum(s & cohort$cdiff), a,
                note = "primary outcome; need >= 50 overall (J17)"),
      count_row("outcomes", "cdiff_events_inpatient_only", sum(s & cohort$cdiff_inpatient), a, note = "S4"),
      count_row("outcomes", "cdiff_events_2009_index_only", sum(s09 & cohort$cdiff), a, note = "S6"),
      count_row("outcomes", "pneumonia_hosp_events", sum(s & cohort$pneumonia_hosp), a, note = "J17 fallback"),
      count_row("outcomes", "cataract_events", sum(s & cohort$cataract), a, note = "negative control"),
      count_row("outcomes", "deaths_during_follow_up", sum(s & died_fu), a, note = "competing event"),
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
#' @param db_path DuckDB file from [load_raw()].
#' @param codelist_dir Folder with code-list CSVs.
#' @param ndc_sample Optional output of [ndc_sample_status()].
#' @return Data frame of aggregate counts: section, metric, arm, value, note.
feasibility_counts <- function(db_path, codelist_dir = "inst/codelists", ndc_sample = NULL) {
  con <- DBI::dbConnect(duckdb::duckdb(), db_path, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  cl <- register_codelists(con, codelist_dir)
  acid_codes <- cl$ndc$code[cl$ndc$group %in% c("ppi", "h2ra")]
  hp_pack_ndcs <- intersect(acid_codes, cl$ndc$code[cl$ndc$group == "antibiotic"])

  cand <- build_candidates(con, cl$icd9$code[cl$icd9$group == "cdiff"], hp_pack_ndcs)
  flow <- cohort_flow(cand)
  cand$inconsistent <- !is.na(cand$cov_end) & cand$cov_end <= cand$index_date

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
    feas_outcomes(con, cand[flow$eligible, ], cl$icd9)
  )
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
