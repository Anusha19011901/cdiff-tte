test_that("SMD by hand: continuous and binary, weighted and unweighted", {
  treat <- c(1, 1, 0, 0)
  # continuous: means 2 vs 0; variances 2 and 2 -> SD 2^0.5 -> SMD 2 / sqrt(2)
  expect_equal(smd(c(1, 3, -1, 1), treat), 2 / sqrt(2))
  # binary: 0.5 vs 0 -> pooled sd sqrt((0.25 + 0) / 2)
  expect_equal(smd(c(1, 0, 0, 0), treat), 0.5 / sqrt(0.125))
  # weights move only the numerator: weight 3 on the treated 1 -> mean 0.75
  expect_equal(smd(c(1, 0, 0, 0), treat, c(3, 1, 1, 1)), 0.75 / sqrt(0.125))
  expect_equal(smd(c(1, 1, 1, 1), treat), 0)
})

test_that("hand SMDs equal cobalt's, and weighting balances a confounded sample", {
  bd <- fake_baseline(2000, seed = 4)
  w <- cohort_weights(fit_ps(bd))
  bal <- balance_table(bd, w)
  expect_equal(bal$smd_weighted, bal$cobalt_smd_weighted, tolerance = 1e-8)
  expect_equal(bal$smd_unweighted, bal$cobalt_smd_unweighted, tolerance = 1e-8)
  # Prior GI bleed drives treatment in the fake data: imbalanced before, balanced after
  gi <- bal[bal$variable == "prior_gi_bleed_ulcer", ]
  expect_gt(abs(gi$smd_unweighted), 0.1)
  expect_lt(abs(gi$smd_weighted), 0.1)
})

test_that("balance gate passes when all |SMD| < 0.1 and stops otherwise", {
  ok <- data.frame(variable = c("a", "b"), smd_weighted = c(0.05, -0.09), balanced = TRUE)
  expect_true(check_balance(ok)$passed)
  bad <- data.frame(variable = c("a", "b"), smd_weighted = c(0.05, -0.12), balanced = c(TRUE, FALSE))
  expect_error(check_balance(bad), "b -0.120")
})
