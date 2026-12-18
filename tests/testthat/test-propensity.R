test_that("spline knots: 5/35/65/95th percentiles, with a fallback for piled-up counts", {
  k <- spline_knots(1:100)
  expect_equal(k$boundary, unname(quantile(1:100, c(.05, .95))))
  expect_equal(k$interior, unname(quantile(1:100, c(.35, .65))))
  # 80% zeros: percentiles collapse, so the interior knot falls back to observed values
  x <- c(rep(0, 80), rep(1, 10), rep(2, 6), rep(5, 4))
  k <- spline_knots(x)
  expect_equal(k$boundary, c(0, 2))
  expect_equal(k$interior, 1)
  expect_error(spline_knots(rep(3, 10)), "constant")
})

test_that("design matrix: spline bases, race indicators with White as reference", {
  bd <- fake_baseline(300)
  d <- ps_design(bd)
  expect_false("race_white" %in% names(d$design))
  expect_true(all(c("race_black", "race_hispanic", "race_other") %in% names(d$design)))
  expect_equal(sum(grepl("^age_ns", names(d$design))), length(d$knots$age$interior) + 1)
  expect_false(any(c("age", "n_distinct_drugs") %in% names(d$design)))
  # Same knots reproduce the same design
  expect_equal(ps_design(bd, d$knots)$design, d$design)
})

test_that("c statistic from ranks", {
  expect_equal(c_statistic(c(.1, .2, .8, .9), c(0, 0, 1, 1)), 1)
  expect_equal(c_statistic(c(.9, .8, .2, .1), c(0, 0, 1, 1)), 0)
  expect_equal(c_statistic(c(.5, .5, .5, .5), c(0, 1, 0, 1)), 0.5)
})

test_that("fit_ps recovers the treatment model and returns no extra person-level data", {
  bd <- fake_baseline(3000, seed = 2)
  fit <- fit_ps(bd)
  expect_named(fit, c("ps", "coefficients", "fit", "knots"))
  expect_named(fit$ps, c("id", "treatment", "ppi", "ps"))
  co <- fit$coefficients
  # Simulated log-odds 0.8 for prior GI bleed
  expect_equal(co$estimate[co$term == "prior_gi_bleed_ulcer"], 0.8, tolerance = 0.25)
  expect_gt(fit$fit$c_statistic, 0.6)
  expect_true(all(fit$ps$ps > 0 & fit$ps$ps < 1))
})
