D <- as.Date

# Minimal cohort/events frames for derive_followup() (no database needed)
fu_case <- function(index, death = NA, j4 = NA, j19 = NA, missing = NA,
                    cdiff = NA, cdiff_ip = NA, pneu = NA, cat = NA) {
  cov <- suppressWarnings(min(D(c(j4, j19, missing)), na.rm = TRUE))
  if (!is.finite(cov)) cov <- D(NA)
  list(
    cohort = data.frame(id = "X", index_date = D(index), death = D(death), j4_end = D(j4),
                        j19_end = D(j19), missing_end = D(missing), cov_end = cov),
    events = data.frame(id = "X", c_diff_date_raw = D(cdiff), c_diff_inpatient_date = D(cdiff_ip),
                        pneumonia_hosp_date = D(pneu), cataract_date = D(cat))
  )
}
fu_of <- function(...) {
  x <- fu_case(...)
  derive_followup(x$cohort, x$events)
}

test_that("no events: follow-up ends at day 365", {
  f <- fu_of("2009-03-01")
  expect_equal(f$end_of_followup, D("2009-03-01") + 365)
  expect_equal(f$event_type, "censored")
  expect_equal(f$censor_reason, "day_365")
})

test_that("end of data cuts follow-up short for late starters (J14)", {
  f <- fu_of("2010-06-01")
  expect_equal(f$end_of_followup, D("2010-12-31"))
  expect_equal(f$censor_reason, "end_of_data")
})

test_that("death before C. diff is a competing event", {
  f <- fu_of("2009-03-01", death = "2009-08-01", cdiff = "2009-09-01")
  expect_equal(f$event_type, "death")
  expect_equal(f$end_of_followup, D("2009-08-01"))
  expect_true(is.na(f$censor_reason))
})

test_that("C. diff before death is the event; same-day tie goes to C. diff", {
  expect_equal(fu_of("2009-03-01", death = "2009-08-01", cdiff = "2009-05-01")$event_type, "cdiff")
  tie <- fu_of("2009-03-01", death = "2009-08-01", cdiff = "2009-08-01")
  expect_equal(tie$event_type, "cdiff")
  expect_equal(tie$end_of_followup, D("2009-08-01"))
})

test_that("C. diff after censoring is not counted", {
  f <- fu_of("2009-03-01", j4 = "2009-06-30", cdiff = "2009-07-15")
  expect_equal(f$event_type, "censored")
  expect_equal(f$censor_reason, "coverage")
  expect_equal(f$end_of_followup, D("2009-06-30"))
})

test_that("C. diff on the censoring day is counted", {
  f <- fu_of("2009-03-01", j19 = "2009-06-30", cdiff = "2009-06-30")
  expect_equal(f$event_type, "cdiff")
})

test_that("censor reasons: coverage (J4, J21) before hmo (J19) on ties", {
  expect_equal(fu_of("2009-03-01", j19 = "2009-09-30")$censor_reason, "hmo")
  expect_equal(fu_of("2009-03-01", missing = "2009-12-31")$censor_reason, "coverage")
  expect_equal(fu_of("2009-03-01", j4 = "2009-09-30", j19 = "2009-09-30")$censor_reason, "coverage")
})

test_that("end of follow-up is never more than 365 days after index", {
  idx <- D("2009-01-01") + 0:400
  fus <- do.call(rbind, lapply(seq_along(idx), function(i) {
    x <- fu_case(as.character(idx[i]))
    x$cohort$id <- x$events$id <- paste0("P", i)
    derive_followup(x$cohort, x$events)
  }))
  days <- as.numeric(fus$end_of_followup - idx)
  expect_true(all(days <= 365))
  expect_true(all(days >= 0))
})

test_that("events come from the claims: day-366 C. diff ignored, pneumonia principal only", {
  p <- fake_person; n <- fake_ndc
  paths <- make_fake_synpuf(
    people = list(p("LATE"), p("PNEU"), p("CAT"), p("IPONLY")),
    pde = fake_fills(c("LATE", "PNEU", "CAT", "IPONLY"), rep("2009-02-01", 4), rep(n$ppi, 4)),
    outpatient = fake_dx(c("LATE", "PNEU"), c("2010-02-02", "2009-03-01"),  # day 366; outpatient 486
                         c("00845", "486")),
    inpatient = fake_dx(c("PNEU", "PNEU", "IPONLY"),
                        c("2009-04-01", "2009-05-01", "2009-06-01"),
                        c("4820", "4821", "00845"),
                        field = c("ICD9_DGNS_CD_2", "ICD9_DGNS_CD_1", "ICD9_DGNS_CD_9")),
    carrier = fake_dx("CAT", "2009-03-15", "36610", field = "ICD9_DGNS_CD_4"))
  fu <- run_fake_cohort(paths)$followup
  get <- function(id, col) fu[[col]][fu$id == id]
  expect_true(is.na(get("LATE", "c_diff_date_raw")))
  expect_equal(get("LATE", "censor_reason"), "day_365")
  # only the inpatient principal-diagnosis claim counts as a pneumonia admission
  expect_equal(get("PNEU", "pneumonia_hosp_date"), D("2009-05-01"))
  expect_equal(get("CAT", "cataract_date"), D("2009-03-15"))
  expect_equal(get("IPONLY", "c_diff_inpatient_date"), D("2009-06-01"))
  expect_equal(get("IPONLY", "c_diff_date_raw"), D("2009-06-01"))
})
