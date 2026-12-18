test_that("known probabilities give known stabilized weights", {
  treat <- c(1, 1, 0, 0)
  ps <- c(0.5, 0.25, 0.5, 0.75)
  # P(PPI) = 0.5. Treated: 0.5 / ps; untreated: 0.5 / (1 - ps).
  expect_equal(iptw_stabilized(treat, ps), c(1, 2, 1, 2))
  # Marginal probability supplied explicitly
  expect_equal(iptw_stabilized(c(1, 0), c(0.8, 0.8), p_treat = 0.8), c(1, 1 / 0.2 * 0.2))
  expect_equal(iptw_stabilized(c(1, 0), c(0.4, 0.4), p_treat = 0.8), c(2, 0.2 / 0.6))
})

test_that("when ps equals the marginal share for everyone, all weights are 1", {
  treat <- c(rep(1, 3), rep(0, 7))
  expect_equal(iptw_stabilized(treat, rep(0.3, 10)), rep(1, 10))
})

test_that("bad inputs are refused", {
  expect_error(iptw_stabilized(c(1, 0), c(0.5, 1)), "strictly between")
  expect_error(iptw_stabilized(c(1, 0), c(0.5, NA)), "strictly between")
  expect_error(iptw_stabilized(c(1, 2), c(0.5, 0.5)), "0/1")
  expect_error(iptw_stabilized(c(1, 0, 1), c(0.5, 0.5)), "same length")
})

test_that("stabilized weights average about 1 in each arm under a correct model", {
  bd <- fake_baseline(2000, seed = 3)
  w <- cohort_weights(fit_ps(bd))
  s <- weight_summary(w)
  expect_equal(s$mean[s$arm == "PPI"], 1, tolerance = 0.05)
  expect_equal(s$mean[s$arm == "H2RA"], 1, tolerance = 0.05)
  expect_equal(s$n[s$arm == "all"], 2000)
  expect_true(all(s$effective_n <= s$n))
})

test_that("hand-coded weights match WeightIt::weightit(method = 'glm') to 6 decimals", {
  bd <- fake_baseline(400)
  fit <- fit_ps(bd)
  w <- cohort_weights(fit)
  d <- ps_design(bd, fit$knots)$design
  wit <- WeightIt::weightit(ppi ~ ., data = d, method = "glm", estimand = "ATE", stabilize = TRUE)
  expect_equal(w$w, unname(wit$weights), tolerance = 1e-6)
  expect_lt(max(abs(w$w - wit$weights)), 1e-6)
  expect_true(check_weights_weightit(bd, fit, w)$passed)
})

test_that("the WeightIt check fails loudly when weights differ", {
  bd <- fake_baseline(200)
  fit <- fit_ps(bd)
  w <- cohort_weights(fit)
  w$w[1] <- w$w[1] + 1e-4
  expect_error(check_weights_weightit(bd, fit, w), "differ from WeightIt")
})

test_that("effective sample size", {
  expect_equal(ess(rep(1, 10)), 10)
  expect_equal(ess(c(1, 1, 2)), 16 / 6)
})
