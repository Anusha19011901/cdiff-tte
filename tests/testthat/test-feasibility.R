# A tiny fake DE-SynPUF with eight made-up people, each built to hit one rule:
#   P1 eligible PPI user; C. diff on a carrier line field; 2010 Part A = 6 months (J4)
#   P2 eligible H2RA user; 3 HMO months in 2010 (J19); pneumonia admission
#   P3 aged 58 at index                      -> step 3
#   P4 PPI and H2RA on the index date        -> step 2
#   P5 PPI fill in the 365 days before index -> step 6
#   P6 2009 Part A = 3 months (ends before index) -> step 10 (J4 inconsistent)
#   P7 oral vancomycin before index          -> step 8
#   P8 C. diff code on the index date        -> step 7

ppi <- "11111111111"; h2ra <- "22222222222"; vanc <- "33333333333"; other <- "99999999999"

fake_bene <- function(ids, birth, a = 12L, hmo = 0L, death = as.Date(NA)) {
  data.frame(DESYNPUF_ID = ids, BENE_BIRTH_DT = birth, BENE_DEATH_DT = death,
             BENE_HI_CVRAGE_TOT_MONS = a, BENE_SMI_CVRAGE_TOT_MONS = 12L,
             PLAN_CVRG_MOS_NUM = 12L, BENE_HMO_CVRAGE_TOT_MONS = hmo)
}

fake_claims <- function(table, id, date, field, code) {
  cols <- dx_columns()[[table]]
  df <- data.frame(DESYNPUF_ID = id, CLM_FROM_DT = as.Date(date))
  for (cl in cols) df[[cl]] <- NA_character_
  for (i in seq_along(id)) df[i, field[i]] <- code[i]
  df
}

make_fake_db <- function(path) {
  ids <- paste0("P", 1:8)
  born <- as.Date(c("1930-06-01", "1940-01-01", "1950-06-01", rep("1935-01-01", 5)))
  con <- DBI::dbConnect(duckdb::duckdb(), path)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  DBI::dbWriteTable(con, "bene_2008", fake_bene(ids, born))
  DBI::dbWriteTable(con, "bene_2009", fake_bene(ids, born, a = c(12L, 12L, 12L, 12L, 12L, 3L, 12L, 12L)))
  DBI::dbWriteTable(con, "bene_2010", fake_bene(ids, born, a = c(6L, rep(12L, 7)),
                                                hmo = c(0L, 3L, rep(0L, 6))))
  DBI::dbWriteTable(con, "pde", data.frame(
    DESYNPUF_ID = c("P1", "P2", "P3", "P4", "P4", "P5", "P5", "P6", "P7", "P7", "P8", "P1"),
    SRVC_DT = as.Date(c("2009-03-10", "2010-02-01", "2009-05-01", "2009-04-01", "2009-04-01",
                        "2008-12-01", "2009-02-01", "2009-07-01", "2009-01-15", "2009-04-01",
                        "2009-08-01", "2009-03-01")),
    PROD_SRVC_ID = c(ppi, h2ra, ppi, ppi, h2ra, ppi, ppi, ppi, vanc, ppi, ppi, other),
    DAYS_SUPLY_NUM = c(30L, 30L, 30L, 30L, 30L, 30L, 30L, 30L, 10L, 30L, 30L, 0L)
  ))
  DBI::dbWriteTable(con, "carrier", fake_claims("carrier", "P1", "2009-06-01", "LINE_ICD9_DGNS_CD_13", "00845"))
  DBI::dbWriteTable(con, "outpatient", fake_claims("outpatient", c("P8", "P2"), c("2009-08-01", "2010-04-01"),
                                                   c("ICD9_DGNS_CD_3", "ICD9_DGNS_CD_1"), c("00845", "486")))
  DBI::dbWriteTable(con, "inpatient", fake_claims("inpatient", "P2", "2010-05-01", "ICD9_DGNS_CD_1", "4820"))
}

make_fake_codelists <- function(dir) {
  row <- function(code, group) data.frame(code = code, description = "fake", group = group,
                                          source = "test", date_accessed = "2026-12-18")
  drug <- function(code, group) data.frame(code = code, group = group, ingredient = "fake", rxcui = "1")
  utils::write.csv(rbind(drug(ppi, "ppi"), drug(h2ra, "h2ra")), file.path(dir, "ndc_acid_suppression.csv"), row.names = FALSE)
  utils::write.csv(drug("44444444444", "antibiotic"), file.path(dir, "ndc_antibiotics.csv"), row.names = FALSE)
  utils::write.csv(drug(vanc, "oral_vancomycin"), file.path(dir, "ndc_oral_vancomycin.csv"), row.names = FALSE)
  utils::write.csv(rbind(row("00845", "cdiff"), row("482", "pneumonia"), row("486", "pneumonia"),
                         row("578", "gi_bleed_ulcer"), row("366", "cataract")),
                   file.path(dir, "icd9_diagnoses.csv"), row.names = FALSE)
}

get_value <- function(x, metric, arm = "all") x$value[x$metric == metric & x$arm == arm]

test_that("cohort flow applies each eligibility rule in order", {
  dir <- withr::local_tempdir()
  db <- file.path(dir, "fake.duckdb")
  make_fake_db(db)
  make_fake_codelists(dir)
  x <- feasibility_counts(db, dir)

  flow <- x[x$section == "cohort_flow" & x$arm == "all", ]
  expect_equal(flow$value, c(8, 7, 6, 6, 6, 5, 4, 3, 3, 2))
  expect_equal(get_value(x, "1_first_ppi_h2ra_fill_2009_2010", "both"), 1)
  expect_equal(get_value(x, "excluded_inconsistent_coverage_record"), 1)
  expect_equal(get_value(x, "eligible_people", "ppi"), 1)
  expect_equal(get_value(x, "eligible_people", "h2ra"), 1)
})

test_that("outcomes and coverage censoring follow J4, J10, J17 and J19", {
  dir <- withr::local_tempdir()
  db <- file.path(dir, "fake.duckdb")
  make_fake_db(db)
  make_fake_codelists(dir)
  x <- feasibility_counts(db, dir)

  # P1: C. diff found in a carrier line field (J10)
  expect_equal(get_value(x, "cdiff_events_any_field", "ppi"), 1)
  expect_equal(get_value(x, "cdiff_events_inpatient_only"), 0)
  # P2: inpatient principal 4820 counts; the outpatient 486 does not (J17)
  expect_equal(get_value(x, "pneumonia_hosp_events", "h2ra"), 1)
  # P2 censored at end of Sept 2010 by J19; P1's J4 date (June 2010) is after day 365
  expect_equal(get_value(x, "censored_by_j19_hmo"), 1)
  expect_equal(get_value(x, "censored_by_j4_abd_months"), 0)
  expect_equal(get_value(x, "people_with_any_j4_date"), 1)
  # P1 follows 365 days; P2 from 2010-02-01 to 2010-09-30 = 241 days
  expect_equal(get_value(x, "median_follow_up_days", "h2ra"), 241)
  expect_equal(get_value(x, "median_follow_up_days", "ppi"), 365)
})

test_that("feasibility output is aggregate only", {
  dir <- withr::local_tempdir()
  db <- file.path(dir, "fake.duckdb")
  make_fake_db(db)
  make_fake_codelists(dir)
  x <- feasibility_counts(db, dir)
  expect_named(x, c("section", "metric", "arm", "value", "note"))
  expect_type(x$value, "double")
  expect_false(any(grepl("^P[0-9]$", unlist(x))))
  expect_equal(get_value(x, "pde_rows_days_supply_zero"), 1)

  out <- write_feasibility(x, file.path(dir, "out", "f.csv"))
  expect_true(file.exists(out))
})

test_that("count_row builds one tidy row", {
  r <- count_row("s", "m", 3L, note = "n")
  expect_equal(nrow(r), 1)
  expect_equal(r$value, 3)
  expect_equal(r$arm, "all")
})
