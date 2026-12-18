test_that("baseline_data keeps only treatment and Section 3 covariates (blinded)", {
  co <- data.frame(id = c("a", "b"), treatment = c("PPI", "H2RA"), age = c(70, 80),
                   sex = c("female", "male"), race = c("white", "hispanic"),
                   n_inpatient_stays = 0:1, n_outpatient_visits = 2:3, n_distinct_drugs = 4:5,
                   prior_antibiotic = 0:1, prior_gi_bleed_ulcer = 1:0, index_year = c(2009L, 2010L),
                   event_type = c("cdiff", "censored"), c_diff_date_raw = as.Date(c("2009-05-01", NA)))
  for (v in grep("^cc_", names(covariate_labels()), value = TRUE)) co[[v]] <- 0L
  bd <- baseline_data(co)
  expect_equal(names(bd), c("id", "treatment", "ppi", names(covariate_labels())))
  expect_false(any(grepl("event|date|censor|death|followup", names(bd))))
  expect_equal(bd$ppi, c(1L, 0L))
  expect_equal(bd$race_hispanic, c(0L, 1L))
  expect_equal(bd$index_year_2010, c(0L, 1L))
  co$sex[1] <- NA
  expect_error(baseline_data(co), "female \\(1\\)")
})

test_that("Table 1 statistics on a tiny example", {
  bd <- fake_baseline(10)
  bd$treatment <- rep(c("PPI", "H2RA"), each = 5); bd$ppi <- rep(1:0, each = 5)
  bd$age <- c(70, 72, 74, 76, 78, 80, 80, 80, 80, 80)
  bd$female <- c(1, 1, 0, 0, 0, 1, 1, 1, 1, 0)
  bd$n_outpatient_visits <- c(0, 1, 2, 3, 4, 0, 0, 0, 10, 10)
  tab <- table1_by_arm(bd)
  get <- function(v, col) tab[[col]][tab$variable == v]
  expect_equal(get("n", "PPI"), "5")
  expect_equal(get("age", "PPI"), "74.0 (3.2)")
  expect_equal(get("female", "PPI"), "2 (40.0%)")
  expect_equal(get("female", "H2RA"), "4 (80.0%)")
  expect_equal(get("n_outpatient_visits", "PPI"), "2 [1, 3]")
  expect_equal(get("female", "smd"), round(smd(bd$female, bd$ppi), 3))
  expect_equal(nrow(tab), length(covariate_labels()) + 1)
})

test_that("weighted Table 1: weighted n, %, mean, median and both SMDs", {
  bd <- fake_baseline(4)
  bd$treatment <- c("PPI", "PPI", "H2RA", "H2RA"); bd$ppi <- c(1, 1, 0, 0)
  bd$female <- c(1, 0, 1, 0)
  bd$age <- c(70, 80, 70, 80)
  bd$n_outpatient_visits <- c(1, 5, 1, 5)
  w <- c(3, 1, 1, 1)
  tab <- table1_by_arm(bd, w)
  get <- function(v, col) tab[[col]][tab$variable == v]
  expect_equal(get("n", "PPI"), "4")
  expect_equal(get("female", "PPI"), "3 (75.0%)")
  expect_equal(get("female", "H2RA"), "1 (50.0%)")
  expect_equal(get("age", "PPI"), sprintf("%.1f (%.1f)", 72.5, sqrt((3 * 2.5^2 + 7.5^2) / 4)))
  # weight 3 on value 1 and 1 on value 5: 75% of the weight sits at 1
  expect_equal(get("n_outpatient_visits", "PPI"), "1 [1, 1]")
  expect_equal(get("n_outpatient_visits", "H2RA"), "1 [1, 5]")
  expect_equal(get("female", "smd_weighted"), round(smd(bd$female, bd$ppi, w), 3))
  expect_equal(get("female", "smd_unweighted"), round(smd(bd$female, bd$ppi), 3))
  # Equal weights reproduce the unweighted means and percentages
  t1 <- table1_by_arm(bd, rep(1, 4))
  expect_equal(t1$PPI[t1$variable == "female"], table1_by_arm(bd)$PPI[t1$variable == "female"])
})

test_that("weighted quantile", {
  expect_equal(weighted_quantile(c(1, 2, 3, 4), rep(1, 4), c(.25, .5, .75)), c(1, 2, 3))
  expect_equal(weighted_quantile(c(1, 2, 3), c(1, 1, 8), 0.5), 3)
})

test_that("write_table1 writes CSV and HTML without ids", {
  bd <- fake_baseline(50)
  dir <- withr::local_tempdir()
  paths <- write_table1(table1_by_arm(bd), file.path(dir, "t1.csv"), file.path(dir, "t1.html"))
  expect_true(all(file.exists(paths)))
  html <- paste(readLines(paths[2]), collapse = "\n")
  expect_match(html, "<table")
  expect_false(any(vapply(bd$id, grepl, logical(1), x = html, fixed = TRUE)))
})

test_that("overlap: share of each arm outside the other arm's PS range", {
  ps_df <- data.frame(treatment = c("PPI", "PPI", "PPI", "PPI", "H2RA", "H2RA"),
                      ps = c(0.1, 0.4, 0.5, 0.9, 0.3, 0.6))
  ov <- overlap_summary(ps_df)
  ppi <- ov[ov$arm == "PPI", ]
  expect_equal(ppi$n_below_other_range, 1)   # 0.1 < 0.3
  expect_equal(ppi$n_above_other_range, 1)   # 0.9 > 0.6
  expect_equal(ppi$pct_outside_other_range, 50)
  expect_equal(ov$pct_outside_other_range[ov$arm == "H2RA"], 0)
})

test_that("plots are written", {
  bd <- fake_baseline(200)
  fit <- fit_ps(bd)
  w <- cohort_weights(fit)
  dir <- withr::local_tempdir()
  expect_true(file.exists(plot_ps_overlap(fit$ps, file.path(dir, "f", "ps.png"))))
  expect_true(file.exists(plot_love(bd, w, file.path(dir, "f", "love.png"))))
})
