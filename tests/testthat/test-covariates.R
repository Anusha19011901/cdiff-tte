p <- fake_person
n <- fake_ndc

cov_fixture <- function(env = parent.frame()) {
  # Index for everyone: PPI fill on 2009-07-01. Look-back = 2008-07-01 .. 2009-06-30.
  ids <- c("C1", "C2")
  make_fake_synpuf(
    people = list(p("C1", sex = "1", race = "5", chf = c(1, 2, 2)), p("C2")),
    pde = fake_fills(
      id   = c(ids, "C1", "C1", "C1", "C1", "C1", "C1"),
      date = c("2009-07-01", "2009-07-01",
               "2009-06-30",  # abx, last look-back day: counts
               "2009-07-01",  # abx on index day: ignored
               "2008-06-30",  # other drug 366 days before: ignored
               "2008-07-01",  # other drug, first look-back day: counts
               "2009-01-01",  # second amoxicillin fill: same ingredient, counted once
               "2009-08-01"), # after index: ignored
      ndc  = c(n$ppi, n$ppi, n$abx, n$abx, n$other, n$other, n$abx, n$other)),
    inpatient = fake_dx(c("C1", "C1", "C1", "C1"),
                        c("2009-01-10", "2009-01-10", "2009-07-01", "2008-06-30"),
                        c("4280", "4280", "5310", "5310"),
                        clm_id = c("S1", "S1", "S2", "S3")),        # S1 = 2 segment rows
    outpatient = fake_dx(c("C1", "C1", "C1", "C1"),
                         c("2009-02-01", "2009-02-01", "2009-03-01", "2009-07-01"),
                         c("V700", "V700", "5780", "5310")),
    carrier = fake_dx("C2", "2009-07-01", "5310"),   # GI code on index day only
    dir = withr::local_tempdir(.local_envir = env))   # keep the files for the calling test
}

test_that("covariates use only the look-back window, never the index date or later", {
  res <- run_fake_cohort(cov_fixture())
  cv <- res$covariates
  c1 <- cv[cv$id == "C1", ]
  c2 <- cv[cv$id == "C2", ]

  # inpatient: S1 (two segment rows) counts once; S2 on index and S3 before window ignored
  expect_equal(c1$n_inpatient_stays, 1L)
  # outpatient: two distinct dates in window; the index-day visit is ignored
  expect_equal(c1$n_outpatient_visits, 2L)
  # GI bleed from the 5780 outpatient code in the window; C2's only code is on index day
  expect_equal(c1$prior_gi_bleed_ulcer, 1L)
  expect_equal(c2$prior_gi_bleed_ulcer, 0L)
  # antibiotic on the last look-back day counts
  expect_equal(c1$prior_antibiotic, 1L)
  expect_equal(c2$prior_antibiotic, 0L)
  # distinct drugs in window: amoxicillin (mapped) + the unmapped NDC = 2
  expect_equal(c1$n_distinct_drugs, 2L)
  expect_equal(c2$n_distinct_drugs, 0L)
  # window bookkeeping
  expect_equal(c1$lookback_start, as.Date("2008-07-01"))
  expect_equal(c1$lookback_end, as.Date("2009-06-30"))
  expect_equal(c1$last_covariate_date, as.Date("2009-06-30"))
  expect_true(is.na(c2$last_covariate_date))
})

test_that("demographics and chronic flags come from the right files (J5, J7)", {
  res <- run_fake_cohort(cov_fixture())
  cv <- res$covariates
  c1 <- cv[cv$id == "C1", ]
  expect_equal(c1$sex, "male")
  expect_equal(c1$race, "hispanic")
  # CHF is "yes" only in 2008, the year before the 2009 index
  expect_equal(c1$chronic_flags_year, 2008L)
  expect_equal(c1$cc_chf, 1L)
  expect_equal(cv$cc_chf[cv$id == "C2"], 0L)
  expect_equal(c1$index_year, 2009L)
  expect_setequal(grep("^cc_", names(cv), value = TRUE), names(chronic_flag_columns()))
})

test_that("recoding helpers", {
  expect_equal(recode_chronic(c(1L, 2L, NA, 3L)), c(1L, 0L, NA, NA))
  expect_equal(recode_sex(c("1", "2", "9")), c("male", "female", NA))
  expect_equal(recode_race(c("1", "2", "3", "5", "4")), c("white", "black", "other", "hispanic", NA))
})
