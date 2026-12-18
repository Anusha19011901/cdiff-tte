st <- function(...) factor(c(...), levels = c("censored", "event", "death"))

test_that("Aalen-Johansen by hand: known answer, unweighted", {
  # t=1 event (n=4): CIF = 1/4, S = 3/4
  # t=2 death (n=3): S = 1/2, death CIF = 3/4 * 1/3 = 1/4
  # t=3 event (n=2, one censored at 3 still at risk): CIF = 1/4 + 1/2 * 1/2 = 1/2
  aj <- aj_cuminc(c(1, 2, 3, 3), st("event", "death", "censored", "event"), at = c(0.5, 1, 2, 3, 365))
  expect_equal(aj$cif_event, c(0, 0.25, 0.25, 0.5, 0.5))
  expect_equal(aj$cif_death, c(0, 0, 0.25, 0.25, 0.25))
  expect_equal(aj$event_free, c(1, 0.75, 0.5, 0.25, 0.25))
})

test_that("Aalen-Johansen by hand: known answer, weighted", {
  # Weight 2 on the first person: t=1 n=5, d=2 -> 0.4, S=0.6; t=2 n=3 death -> S=0.4, death 0.2;
  # t=3 n=2, event -> 0.4 + 0.4 * 0.5 = 0.6
  aj <- aj_cuminc(c(1, 2, 3, 3), st("event", "death", "censored", "event"), w = c(2, 1, 1, 1), at = 3)
  expect_equal(aj$cif_event, 0.6)
  expect_equal(aj$cif_death, 0.2)
})

test_that("without censoring the CIFs are plain proportions", {
  aj <- aj_cuminc(c(5, 10, 20, 365, 365), st("event", "death", "event", "censored", "censored"))
  expect_equal(aj$cif_event, 2 / 5)
  expect_equal(aj$cif_death, 1 / 5)
})

test_that("a person censored at time 0 changes nothing", {
  t <- c(1, 2, 3, 3); s <- st("event", "death", "censored", "event")
  base <- aj_cuminc(t, s, w = c(2, 1, 1, 1))
  with0 <- aj_cuminc(c(t, 0), factor(c(as.character(s), "censored"), levels(s)), w = c(2, 1, 1, 1, 5))
  expect_equal(with0, base)
})

test_that("hand-coded AJ matches survival::survfit to 6 decimals (weights, ties, time 0)", {
  set.seed(11)
  n <- 300
  d <- data.frame(id = seq_len(n), treatment = sample(c("PPI", "H2RA"), n, TRUE),
                  time = c(0, 0, sample(1:365, n - 2, TRUE)),
                  status = st(c("censored", "censored",
                                sample(c("censored", "event", "death"), n - 2, TRUE, c(.7, .2, .1)))),
                  w = stats::runif(n, 0.5, 2))
  sf <- aj_survfit_at(aj_survfit(d), at = c(100, 365))
  for (a in c("PPI", "H2RA")) {
    k <- d$treatment == a
    hand <- aj_cuminc(d$time[k], d$status[k], d$w[k], at = c(100, 365))
    expect_equal(hand$cif_event, sf$cif_event[sf$treatment == a], tolerance = 1e-6)
    expect_equal(hand$cif_death, sf$cif_death[sf$treatment == a], tolerance = 1e-6)
  }
})

fake_fu_cohort <- function() {
  D <- as.Date
  idx <- D("2009-03-01")
  data.frame(
    id = c("EV", "TIE", "AFTERCOV", "DEATH", "ZERO", "CAT"),
    treatment = c("PPI", "PPI", "H2RA", "H2RA", "PPI", "H2RA"),
    index_date = c(rep(idx, 4), D("2010-12-31"), idx),
    coverage_end_date = D(c(NA, NA, "2009-06-30", NA, NA, NA)),
    end_of_data = D("2010-12-31"),
    death_date = D(c(NA, "2009-05-01", NA, "2009-04-01", NA, NA)),
    c_diff_date_raw = D(c("2009-03-11", "2009-05-01", "2009-07-01", NA, NA, "2009-04-01")),
    cataract_date = D(c(NA, NA, NA, NA, NA, "2009-08-01")),
    c_diff_inpatient_date = D(NA))
}

test_that("competing-risk data: ties, censoring, time 0, and outcome-specific follow-up", {
  co <- fake_fu_cohort()
  crd <- competing_risk_data(co, "c_diff_date_raw")
  get <- function(id, col) crd[[col]][crd$id == id]
  expect_equal(get("EV", "time"), 10)
  expect_equal(as.character(get("EV", "status")), "event")
  expect_equal(as.character(get("TIE", "status")), "event")        # C. diff beats death on the same day
  expect_equal(as.character(get("AFTERCOV", "status")), "censored") # C. diff after coverage end
  expect_equal(get("AFTERCOV", "time"), as.numeric(as.Date("2009-06-30") - as.Date("2009-03-01")))
  expect_equal(as.character(get("DEATH", "status")), "death")
  expect_equal(get("ZERO", "time"), 0)
  expect_equal(as.character(get("ZERO", "status")), "censored")
  expect_equal(get("EV", "time") <= 365, TRUE)
  # Cataract follow-up is not ended by C. diff
  cat <- competing_risk_data(co, "cataract_date")
  expect_equal(as.character(cat$status[cat$id == "CAT"]), "event")
  expect_equal(cat$time[cat$id == "CAT"], as.numeric(as.Date("2009-08-01") - as.Date("2009-03-01")))
})

test_that("itt_estimates: risk difference and ratio from known risks", {
  # PPI: 1 of 4 has the event (no censoring) -> 0.25; H2RA: 1 of 2 -> 0.5
  crd <- data.frame(treatment = c(rep("PPI", 4), "H2RA", "H2RA"),
                    time = c(10, 365, 365, 365, 20, 365),
                    status = st("event", "censored", "censored", "censored", "event", "censored"))
  e <- itt_estimates(crd)
  expect_equal(unname(e[c("risk_PPI", "risk_H2RA", "rd", "rr")]), c(0.25, 0.5, -0.25, 0.5))
  # Weight 3 on the PPI case: 3 / 6 = 0.5 -> RD 0, RR 1
  e <- itt_estimates(crd, c(3, 1, 1, 1, 1, 1))
  expect_equal(unname(e[c("rd", "rr")]), c(0, 1))
})

test_that("outcomes stay blinded unless the balance gate passed", {
  co <- fake_fu_cohort()
  w <- data.frame(id = co$id, w = 1)
  expect_error(itt_outcome_data(co, w, list(passed = FALSE)), "blinded")
  out <- itt_outcome_data(co, w, data.frame(passed = TRUE))
  expect_named(out, c("cdiff", "cataract", "cdiff_inpatient"))
  expect_true(all(out$cdiff$w == 1))
})

test_that("check_itt passes on consistent data and S4 gets no effect estimate", {
  co <- fake_fu_cohort()
  crd <- competing_risk_data(co)
  co$end_of_followup <- co$index_date + crd$time
  co$event_type <- ifelse(crd$status == "event", "cdiff", as.character(crd$status))
  l <- itt_outcome_data(co, data.frame(id = co$id, w = c(1, 2, 1, 1, 1, 3)), data.frame(passed = TRUE))
  chk <- check_itt(co, l)
  expect_true(all(chk$passed))
  expect_false(any(grepl("cdiff_inpatient_iptw", chk$check)))
  s4 <- s4_descriptive(l$cdiff_inpatient)
  expect_named(s4, c("outcome", "treatment", "n", "events", "crude_risk_365"))
  co$event_type[1] <- "censored"
  expect_error(check_itt(co, l), "cdiff_followup_matches_cohort")
})
