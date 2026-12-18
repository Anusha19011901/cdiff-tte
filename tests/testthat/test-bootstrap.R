boot_fixture <- function(n = 300) {
  bd <- fake_baseline(n)
  set.seed(9)
  crd <- data.frame(id = bd$id, treatment = bd$treatment, time = sample(1:365, n, TRUE),
                    status = factor(sample(c("censored", "event", "death"), n, TRUE, c(.75, .2, .05)),
                                    levels = c("censored", "event", "death")))
  crd$w <- 1
  list(bd = bd, crd = list(cdiff = crd[sample(n), ]))   # shuffled: bootstrap must re-align by id
}

test_that("bootstrap is reproducible with a fixed seed and gives B replicates", {
  f <- boot_fixture()
  a <- bootstrap_itt(f$bd, f$crd, B = 4, seed = 7)
  b <- bootstrap_itt(f$bd, f$crd, B = 4, seed = 7)
  expect_equal(a$replicates, b$replicates)
  expect_equal(sort(unique(a$replicates$rep)), 1:4)
  expect_setequal(unique(a$replicates$analysis), c("crude", "iptw"))
  c <- bootstrap_itt(f$bd, f$crd, B = 4, seed = 8)
  expect_false(isTRUE(all.equal(a$replicates$value, c$replicates$value)))
})

test_that("a replicate with every row once reproduces the point estimates", {
  f <- boot_fixture()
  crd <- f$crd$cdiff[match(f$bd$id, f$crd$cdiff$id), ]
  rep1 <- bootstrap_replicate(seq_len(nrow(f$bd)), f$bd, list(cdiff = crd))
  w <- iptw_stabilized(f$bd$ppi, fit_ps(f$bd)$ps$ps)
  est <- itt_estimates(crd, w)
  got <- rep1[rep1$analysis == "iptw", ]
  expect_equal(got$value, unname(est))
})

test_that("percentile CIs from known replicates", {
  boot <- list(replicates = data.frame(outcome = "x", analysis = "crude", measure = "rd",
                                       value = 1:101, rep = 1:101))
  ci <- bootstrap_ci(boot)
  expect_equal(ci$ci_lower, quantile(1:101, 0.025, names = FALSE))
  expect_equal(ci$ci_upper, quantile(1:101, 0.975, names = FALSE))
  expect_equal(ci$n_boot, 101)
})

test_that("results table joins point estimates and CIs; output CSV is aggregate", {
  f <- boot_fixture()
  boot <- bootstrap_itt(f$bd, f$crd, B = 3, seed = 1)
  res <- itt_results_table(f$crd, boot)
  expect_equal(nrow(res), 12)   # 2 analyses x 6 measures
  expect_true(all(res$n_boot == 3))
  counts <- itt_event_counts(f$crd)
  s4 <- data.frame(treatment = c("PPI", "H2RA"), n = 1, events = 0, crude_risk_365 = 0)
  path <- write_itt_results(res, counts, s4, boot, file.path(withr::local_tempdir(), "r.csv"))
  out <- utils::read.csv(path)
  expect_false(any(unlist(out) %in% f$bd$id))
  expect_setequal(unique(out$section), c("estimate", "counts", "s4_descriptive", "bootstrap"))
})
