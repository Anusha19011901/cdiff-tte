p <- fake_person
n <- fake_ndc

test_that("washout: a PPI/H2RA fill up to 365 days before index excludes (J1, eligibility c)", {
  paths <- make_fake_synpuf(
    people = list(p("W365"), p("W366"), p("W2010")),
    pde = fake_fills(
      id   = c("W365", "W365", "W366", "W366", "W2010", "W2010"),
      date = c("2008-07-01", "2009-07-01",   # prior fill exactly 365 days before index
               "2008-06-30", "2009-07-01",   # 366 days before: outside the washout
               "2009-06-01", "2010-03-01"),  # both in 2009-2010: the first is the index (J12)
      ndc  = c(n$h2ra, n$ppi, n$ppi, n$ppi, n$ppi, n$ppi)))
  res <- run_fake_cohort(paths)
  step <- first_failed_step(res)
  expect_equal(step[["W365"]], "6_no_ppi_h2ra_fill_365d_before")
  expect_equal(step[["W366"]], "eligible")
  expect_equal(step[["W2010"]], "eligible")
  expect_equal(res$cand$index_date[res$cand$id == "W2010"], as.Date("2009-06-01"))
})

test_that("both classes on the index date excludes; the other class later does not (eligibility d)", {
  paths <- make_fake_synpuf(
    people = list(p("BOTH"), p("LATER")),
    pde = fake_fills(c("BOTH", "BOTH", "LATER", "LATER"),
                     c("2009-05-01", "2009-05-01", "2009-05-01", "2009-05-02"),
                     c(n$ppi, n$h2ra, n$ppi, n$h2ra)))
  res <- run_fake_cohort(paths)
  step <- first_failed_step(res)
  expect_equal(res$cand$arm[res$cand$id == "BOTH"], "both")
  expect_equal(step[["BOTH"]], "2_not_both_classes_on_index")
  expect_equal(step[["LATER"]], "eligible")
  expect_equal(res$eligible$treatment, "PPI")
})

test_that("an H. pylori pack at index counts as PPI initiation (J23)", {
  paths <- make_fake_synpuf(people = list(p("PACK")),
                            pde = fake_fills("PACK", "2009-05-01", n$pack))
  res <- run_fake_cohort(paths)
  expect_equal(res$eligible$treatment, "PPI")
  expect_equal(res$eligible$combo, 1L)
})

test_that("C. diff in the look-back or on the index date excludes; the day after is an outcome (J9)", {
  paths <- make_fake_synpuf(
    people = list(p("IDX"), p("DAY365"), p("DAY366"), p("AFTER")),
    pde = fake_fills(c("IDX", "DAY365", "DAY366", "AFTER"), rep("2009-07-01", 4), rep(n$ppi, 4)),
    carrier = fake_dx(c("IDX", "DAY365", "DAY366", "AFTER"),
                      c("2009-07-01", "2008-07-01", "2008-06-30", "2009-07-02"),
                      "00845", field = "LINE_ICD9_DGNS_CD_7"))
  res <- run_fake_cohort(paths)
  step <- first_failed_step(res)
  expect_equal(step[["IDX"]], "7_no_cdiff_365d_before_or_index")
  expect_equal(step[["DAY365"]], "7_no_cdiff_365d_before_or_index")
  expect_equal(step[["DAY366"]], "eligible")
  expect_equal(step[["AFTER"]], "eligible")
  fu <- res$followup
  expect_equal(fu$event_type[fu$id == "AFTER"], "cdiff")
  expect_equal(fu$c_diff_date_raw[fu$id == "AFTER"], as.Date("2009-07-02"))
})

test_that("age, prior-year coverage, HMO, oral vancomycin and death rules (a, b, f, h)", {
  paths <- make_fake_synpuf(
    people = list(p("AGE65", birth = "1944-05-01"),    # 65 on the index date
                  p("AGE64", birth = "1944-05-02"),    # 65 the day after
                  p("PARTD", d = c(11, 12, 12)),       # 11 months of Part D in 2008
                  p("HMO", hmo = c(1, 0, 0)),          # 1 HMO month in 2008
                  p("VANC"),
                  p("DEAD", death = "2009-04-30")),
    pde = fake_fills(c("AGE65", "AGE64", "PARTD", "HMO", "VANC", "VANC", "DEAD"),
                     c(rep("2009-05-01", 4), "2009-01-15", "2009-05-01", "2009-05-01"),
                     c(n$ppi, n$ppi, n$ppi, n$ppi, n$vanc, n$ppi, n$ppi)))
  res <- run_fake_cohort(paths)
  step <- first_failed_step(res)
  expect_equal(step[["AGE65"]], "eligible")
  expect_equal(step[["AGE64"]], "3_age_65_plus")
  expect_equal(step[["PARTD"]], "4_prev_year_A_B_D_12_months")
  expect_equal(step[["HMO"]], "5_prev_year_hmo_0_months")
  expect_equal(step[["VANC"]], "8_no_oral_vancomycin_365d_before")
  expect_equal(step[["DEAD"]], "9_alive_at_index")
})

test_that("coverage-end rules J4, J19, J21 and the year of death", {
  paths <- make_fake_synpuf(
    people = list(p("J4", a = c(12, 12, 6)),              # 2010: 6 months of Part A
                  p("J19", hmo = c(0, 0, 3)),             # 2010: 3 HMO months
                  p("J21", in_year = c(TRUE, TRUE, FALSE)), # no 2010 record, alive
                  p("DEATHYR", a = c(12, 12, 4), death = "2010-04-15"),
                  p("INCONS", a = c(12, 3, 12))),         # 2009: coverage ends 31 Mar
    pde = fake_fills(c("J4", "J19", "J21", "DEATHYR", "INCONS"),
                     c("2010-03-01", "2010-03-01", "2009-06-01", "2010-01-10", "2009-07-01"),
                     rep(n$ppi, 5)))
  res <- run_fake_cohort(paths)
  step <- first_failed_step(res)
  expect_equal(step[["INCONS"]], "10_consistent_coverage_record")
  fu <- res$followup
  get <- function(id, col) fu[[col]][fu$id == id]
  expect_equal(get("J4", "coverage_end_date"), as.Date("2010-06-30"))
  expect_equal(get("J4", "censor_reason"), "coverage")
  expect_equal(get("J19", "coverage_end_date"), as.Date("2010-09-30"))
  expect_equal(get("J19", "censor_reason"), "hmo")
  expect_equal(get("J21", "coverage_end_date"), as.Date("2009-12-31"))
  expect_equal(get("J21", "censor_reason"), "coverage")
  # A short count in the year of death doesn't censor; death ends follow-up.
  expect_true(is.na(get("DEATHYR", "coverage_end_date")))
  expect_equal(get("DEATHYR", "event_type"), "death")
  expect_equal(get("DEATHYR", "end_of_followup"), as.Date("2010-04-15"))
})

test_that("cohort_flow_table counts down and records exclusions", {
  paths <- make_fake_synpuf(
    people = list(p("A"), p("B", birth = "1950-01-01")),
    pde = fake_fills(c("A", "B"), c("2009-05-01", "2009-05-01"), c(n$ppi, n$h2ra)))
  res <- run_fake_cohort(paths)
  tab <- cohort_flow_table(res$cand)
  expect_equal(nrow(tab), 10)
  expect_equal(tab$n_all[1], 2)
  expect_equal(tab$n_all[10], 1)
  expect_equal(tab$excluded_all[tab$step == "3_age_65_plus"], 1)
  expect_true(all(diff(tab$n_all) <= 0))
})
