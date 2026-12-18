# Baseline covariates, protocol v1.0 Section 3. Claims and fills are taken from
# the look-back window index - 365 to index - 1; nothing on or after the index
# date is used. Chronic-condition flags come from the previous calendar year's
# beneficiary file (J7).

#' Chronic-condition flag columns (BEN-13 to BEN-23) and their covariate names
chronic_flag_columns <- function() {
  cols <- c("SP_ALZHDMTA", "SP_CHF", "SP_CHRNKIDN", "SP_CNCR", "SP_COPD", "SP_DEPRESSN",
            "SP_DIABETES", "SP_ISCHMCHT", "SP_OSTEOPRS", "SP_RA_OA", "SP_STRKETIA")
  stats::setNames(cols, paste0("cc_", tolower(sub("^SP_", "", cols))))
}

#' Recode a chronic-condition flag: 1 = yes -> 1, 2 = no -> 0 (BEN-13 to BEN-23)
recode_chronic <- function(x) {
  ifelse(is.na(x), NA_integer_, ifelse(x == 1L, 1L, ifelse(x == 2L, 0L, NA_integer_)))
}

#' Recode sex (BEN-4): 1 = male, 2 = female
recode_sex <- function(x) {
  c("1" = "male", "2" = "female")[as.character(x)] |> unname()
}

#' Recode race (BEN-5): 1 White, 2 Black, 3 Others, 5 Hispanic (no code 4)
recode_race <- function(x) {
  c("1" = "white", "2" = "black", "3" = "other", "5" = "hispanic")[as.character(x)] |> unname()
}

#' Build all Section 3 covariates for the cohort (one collected query)
#'
#' Besides the covariates, returns columns that let the validation target prove
#' no post-index information was used: lookback_start, lookback_end,
#' chronic_flags_year and last_covariate_date (latest claim or fill date that fed
#' any covariate).
#'
#' @param con DuckDB connection from [with_synpuf()].
#' @param cl Code lists.
#' @param cohort Data frame with `id`, `index_date` (e.g. from [select_eligible()]).
#' @return Data frame, one row per person in `cohort`.
build_covariates <- function(con, cl, cohort) {
  lb <- study_dates()$lookback
  duckdb::duckdb_register(con, "cov_base", data.frame(id = cohort$id, index_date = cohort$index_date))
  on.exit(duckdb::duckdb_unregister(con, "cov_base"), add = TRUE)
  base <- dplyr::tbl(con, "cov_base") |>
    dplyr::mutate(lookback_start = index_date - !!lb, lookback_end = index_date - 1L,
                  index_year = year(index_date), chronic_flags_year = year(index_date) - 1L)

  # Restrict events (id, dt) to each person's look-back window.
  in_window <- function(events) {
    events |>
      dplyr::inner_join(dplyr::select(base, id, lookback_start, lookback_end), by = "id") |>
      dplyr::filter(!is.na(dt), dt >= lookback_start, dt <= lookback_end)
  }

  # Sex and race from the 2008 file, like birth date (J5).
  demo <- dplyr::tbl(con, "bene_2008") |>
    dplyr::select(id = DESYNPUF_ID, sex_cd = BENE_SEX_IDENT_CD, race_cd = BENE_RACE_CD)

  # Chronic-condition flags from the calendar year before index (J7).
  flags <- chronic_flag_columns()
  chronic <- Reduce(dplyr::union_all, lapply(2008:2010, function(y) {
    dplyr::tbl(con, paste0("bene_", y)) |>
      dplyr::select(id = DESYNPUF_ID, dplyr::all_of(flags)) |>
      dplyr::mutate(chronic_flags_year = !!as.integer(y))
  }))

  # Inpatient stays = distinct claims (J8); J22: undated claims dropped by in_window.
  ip <- dplyr::tbl(con, "inpatient") |>
    dplyr::select(id = DESYNPUF_ID, dt = CLM_FROM_DT, clm = CLM_ID) |>
    in_window() |>
    dplyr::group_by(id) |>
    dplyr::summarise(n_inpatient_stays = dplyr::n_distinct(clm), last_ip = max(dt, na.rm = TRUE))

  # Outpatient visits = distinct claim start dates (J8).
  op <- dplyr::tbl(con, "outpatient") |>
    dplyr::select(id = DESYNPUF_ID, dt = CLM_FROM_DT) |>
    in_window() |>
    dplyr::group_by(id) |>
    dplyr::summarise(n_outpatient_visits = dplyr::n_distinct(dt), last_op = max(dt, na.rm = TRUE))

  # Distinct drugs (J13): mapped ingredient where the NDC is on a code list,
  # otherwise the NDC itself.
  rx <- dplyr::tbl(con, "pde") |>
    dplyr::select(id = DESYNPUF_ID, dt = SRVC_DT, ndc = PROD_SRVC_ID) |>
    in_window() |>
    dplyr::left_join(dplyr::tbl(con, "cl_drug_key"), by = c(ndc = "code")) |>
    dplyr::mutate(drug = dplyr::coalesce(ingredient, ndc)) |>
    dplyr::group_by(id) |>
    dplyr::summarise(n_distinct_drugs = dplyr::n_distinct(drug), last_rx = max(dt, na.rm = TRUE))

  # Prior antibiotic fill (J13 list).
  abx <- drug_fills(con, "antibiotic") |>
    dplyr::select(id, dt) |>
    in_window() |>
    dplyr::group_by(id) |>
    dplyr::summarise(prior_antibiotic = 1L, last_abx = max(dt, na.rm = TRUE))

  # Prior GI bleed or ulcer: ICD-9 531-534, 578, any diagnosis field (J10, J13).
  gi <- dx_events(con, icd9_codes(cl, "gi_bleed_ulcer")) |>
    in_window() |>
    dplyr::group_by(id) |>
    dplyr::summarise(prior_gi_bleed_ulcer = 1L, last_gi = max(dt, na.rm = TRUE))

  out <- base |>
    dplyr::left_join(demo, by = "id") |>
    dplyr::left_join(chronic, by = c("id", "chronic_flags_year")) |>
    dplyr::left_join(ip, by = "id") |>
    dplyr::left_join(op, by = "id") |>
    dplyr::left_join(rx, by = "id") |>
    dplyr::left_join(abx, by = "id") |>
    dplyr::left_join(gi, by = "id") |>
    dplyr::mutate(last_covariate_date = greatest(last_ip, last_op, last_rx, last_abx, last_gi)) |>
    dplyr::collect()

  res <- data.frame(id = out$id, sex = recode_sex(out$sex_cd), race = recode_race(out$race_cd))
  # select(all_of(flags)) above already renamed SP_* to the cc_* names.
  for (nm in names(flags)) res[[nm]] <- recode_chronic(out[[nm]])
  zero_if_na <- function(x) ifelse(is.na(x), 0L, as.integer(x))
  res$n_inpatient_stays    <- zero_if_na(out$n_inpatient_stays)
  res$n_outpatient_visits  <- zero_if_na(out$n_outpatient_visits)
  res$n_distinct_drugs     <- zero_if_na(out$n_distinct_drugs)
  res$prior_antibiotic     <- zero_if_na(out$prior_antibiotic)
  res$prior_gi_bleed_ulcer <- zero_if_na(out$prior_gi_bleed_ulcer)
  res$index_year           <- as.integer(out$index_year)
  res$lookback_start       <- out$lookback_start
  res$lookback_end         <- out$lookback_end
  res$chronic_flags_year   <- as.integer(out$chronic_flags_year)
  res$last_covariate_date  <- out$last_covariate_date
  res
}

#' Pipeline wrapper: covariates from the database file
covariates_db <- function(db_path, codelist_dir, cohort) {
  with_synpuf(db_path, codelist_dir, function(con, cl) build_covariates(con, cl, cohort))
}
