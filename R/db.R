# Shared database helpers: connection, code lists, beneficiary records,
# diagnosis events, drug fills and look-back windows. All return lazy dbplyr
# tables; callers collect() once at the end of their step.

#' Fixed study dates (protocol v1.0, Section 2)
study_dates <- function() {
  list(
    index_start  = as.Date("2009-01-01"), # time zero window starts (2008 = look-back only)
    index_end    = as.Date("2010-12-31"),
    end_of_data  = as.Date("2010-12-31"), # J14
    lookback     = 365L,                   # Section 3 and eligibility (c), (e), (h)
    followup     = 365L                    # day 365 cap
  )
}

#' Open the DuckDB file read-only, register code lists, run `fn`, disconnect
#'
#' Read-only so pipeline steps can never change `data/synpuf.duckdb` (which
#' would also make targets think the raw load is out of date).
#'
#' @param db_path DuckDB file from [load_raw()].
#' @param codelist_dir Folder with the code-list CSVs.
#' @param fn Function of `(con, cl)`, where `cl` is from [register_codelists()].
#' @return Whatever `fn` returns.
with_synpuf <- function(db_path, codelist_dir, fn) {
  con <- DBI::dbConnect(duckdb::duckdb(), db_path, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  cl <- register_codelists(con, codelist_dir)
  duckdb::duckdb_register(con, "fu_years", data.frame(yr = 2009:2010))
  fn(con, cl)
}

#' Register code lists in DuckDB and return them
#'
#' Registers `cl_ndc` (code, grp, ingredient; one row per code and group) and
#' `cl_drug_key` (code, ingredient; one row per code, used to count distinct
#' drugs, J13).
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
  duckdb::duckdb_register(con, "cl_ndc",
                          data.frame(code = ndc$code, grp = ndc$group, ingredient = ndc$ingredient))
  key <- stats::aggregate(ingredient ~ code, data = ndc, FUN = min)
  duckdb::duckdb_register(con, "cl_drug_key", key)
  list(ndc = ndc, icd9 = read_codelist(file.path(codelist_dir, "icd9_diagnoses.csv")))
}

#' ICD-9 prefixes for one code-list group
icd9_codes <- function(cl, group) {
  codes <- cl$icd9$code[cl$icd9$group == group]
  if (length(codes) == 0) stop("No ICD-9 codes for group ", group, call. = FALSE)
  codes
}

#' NDCs that are on both the acid-suppression and antibiotic lists (J20, J23)
combo_ndcs <- function(cl) {
  intersect(cl$ndc$code[cl$ndc$group %in% c("ppi", "h2ra")],
            cl$ndc$code[cl$ndc$group == "antibiotic"])
}

#' Diagnosis columns per claim table (J10: every diagnosis field)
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

#' Dated diagnosis events matching ICD-9 prefixes (lazy: id, dt)
#'
#' J9: event date = CLM_FROM_DT. J10: all diagnosis fields. J11: prefix match.
#' J22: claims without a start date are dropped.
#'
#' @param con DuckDB connection.
#' @param prefixes ICD-9 prefixes.
#' @param tables Claim tables to search.
#' @param principal_only Keep only the principal diagnosis (ICD9_DGNS_CD_1; J17).
dx_events <- function(con, prefixes, tables = names(dx_columns()), principal_only = FALSE) {
  rx <- icd9_prefix_regex(prefixes)
  ev <- dx_long(con, tables) |>
    dplyr::filter(regexp_matches(code, !!rx), !is.na(from_dt))
  if (principal_only) ev <- dplyr::filter(ev, field == "ICD9_DGNS_CD_1")
  ev |> dplyr::distinct(id, from_dt) |> dplyr::rename(dt = from_dt)
}

#' Drug fills for code-list groups (lazy: id, dt, ndc, grp, ingredient; J1, J20)
#'
#' @param con DuckDB connection with `cl_ndc` registered.
#' @param groups Code-list groups, e.g. c("ppi", "h2ra").
drug_fills <- function(con, groups) {
  dplyr::tbl(con, "pde") |>
    dplyr::select(id = DESYNPUF_ID, dt = SRVC_DT, ndc = PROD_SRVC_ID) |>
    dplyr::inner_join(dplyr::filter(dplyr::tbl(con, "cl_ndc"), grp %in% !!groups),
                      by = c(ndc = "code"))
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

#' Earliest death date per person (J6, lazy: id, death, n_death_dates)
death_dates <- function(con) {
  bene_all(con) |>
    dplyr::filter(!is.na(death)) |>
    dplyr::group_by(id) |>
    dplyr::summarise(death = min(death, na.rm = TRUE), n_death_dates = dplyr::n_distinct(death))
}

#' People with an event in the look-back window before index (lazy: id)
#'
#' Window = index - 365 to index - 1, or to index itself when
#' `include_index = TRUE` (used for prior C. diff, eligibility (e) / J9).
#'
#' @param events Lazy table with `id`, `dt`.
#' @param idx Lazy table with `id`, `index_date`.
#' @param include_index Include the index date in the window.
in_lookback <- function(events, idx, include_index = FALSE) {
  x <- events |>
    dplyr::inner_join(dplyr::select(idx, id, index_date), by = "id") |>
    dplyr::filter(dt >= index_date - !!study_dates()$lookback)
  x <- if (include_index) dplyr::filter(x, dt <= index_date) else dplyr::filter(x, dt < index_date)
  dplyr::distinct(x, id)
}
