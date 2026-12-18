p <- fake_person
n <- fake_ndc

small_cohort <- function() {
  paths <- make_fake_synpuf(
    people = list(p("A"), p("B"), p("C", death = "2009-09-01"), p("D")),
    pde = fake_fills(c("A", "B", "C", "D"),
                     c("2009-03-01", "2009-03-01", "2009-03-01", "2010-12-31"),
                     c(n$ppi, n$h2ra, n$ppi, n$ppi)),
    carrier = fake_dx("A", "2009-05-01", "00845"))
  run_fake_cohort(paths)$cohort
}

small_expected <- function() list(n_all = 4, cdiff_all = 1, cdiff_ppi = 1, cdiff_h2ra = 0)

test_that("a correct cohort passes every check", {
  co <- small_cohort()
  chk <- validate_cohort(co, small_expected())
  expect_true(all(chk$passed))
  expect_equal(nrow(co), 4)
  expect_setequal(co$event_type, c("cdiff", "censored", "death"))
  # D starts on the last day of data: 0 days, allowed and reported
  expect_match(chk$detail[chk$check == "end_of_followup_after_index"], "^1 people")
})

test_that("validation fails loudly on each kind of problem", {
  co <- small_cohort()
  exp <- small_expected()
  expect_error(validate_cohort(rbind(co, co[1, ]), modifyList(exp, list(n_all = 5))), "one_row_per_id")
  bad <- co; bad$c_diff_date_raw[bad$id == "A"] <- bad$index_date[bad$id == "A"]
  expect_error(validate_cohort(bad, exp), "no_c_diff_on_or_before_index")
  bad <- co; bad$end_of_followup[1] <- bad$index_date[1] + 366
  expect_error(validate_cohort(bad, exp), "end_of_followup_within_365_days")
  bad <- co; bad$last_covariate_date[1] <- bad$index_date[1]
  expect_error(validate_cohort(bad, exp), "covariate_claims_before_index")
  bad <- co; bad$lookback_end[1] <- bad$index_date[1]
  expect_error(validate_cohort(bad, exp), "lookback_window_ends_before_index")
  expect_error(validate_cohort(co, modifyList(exp, list(cdiff_ppi = 2))), "cdiff_ppi_matches_protocol \\(1 vs 2\\)")
  expect_error(validate_cohort(co, exp, allow_zero_at_end_of_data = FALSE), "end_of_followup_after_index")
})

test_that("cohort_summary is aggregate only", {
  co <- small_cohort()
  s <- cohort_summary(co)
  expect_named(s, c("section", "metric", "arm", "value"))
  expect_false(any(unlist(s) %in% co$id))
  expect_equal(s$value[s$section == "cohort" & s$arm == "all"], 4)
  expect_equal(s$value[s$section == "event_type" & s$metric == "cdiff" & s$arm == "PPI"], 1)
  expect_true(all(c("followup_days_median", "followup_days_q1", "followup_days_q3") %in% s$metric))
  expect_true("treatment_n_missing" %in% s$metric)
})

test_that("assemble_cohort keeps one row per eligible person, id and treatment first", {
  co <- small_cohort()
  expect_equal(names(co)[1:3], c("id", "index_date", "treatment"))
  expect_equal(anyDuplicated(co$id), 0)
})
