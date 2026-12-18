# Fake blinded baseline data (as from baseline_data()) for the PS-stage tests.
# Treatment depends on age, a chronic flag and the counts, so weighting has
# something to correct.
fake_baseline <- function(n = 400, seed = 1) {
  set.seed(seed)
  race <- sample(c("white", "black", "hispanic", "other"), n, TRUE, c(.8, .1, .05, .05))
  bd <- data.frame(id = sprintf("F%04d", seq_len(n)),
                   age = round(stats::runif(n, 65, 95)),
                   female = stats::rbinom(n, 1, 0.6),
                   race_white = as.integer(race == "white"),
                   race_black = as.integer(race == "black"),
                   race_hispanic = as.integer(race == "hispanic"),
                   race_other = as.integer(race == "other"))
  for (v in grep("^cc_", names(covariate_labels()), value = TRUE)) bd[[v]] <- stats::rbinom(n, 1, 0.3)
  bd$n_inpatient_stays <- stats::rpois(n, 0.3)
  bd$n_outpatient_visits <- stats::rpois(n, 3)
  bd$n_distinct_drugs <- stats::rpois(n, 25)
  bd$prior_antibiotic <- stats::rbinom(n, 1, 0.6)
  bd$prior_gi_bleed_ulcer <- stats::rbinom(n, 1, 0.15)
  bd$index_year_2010 <- stats::rbinom(n, 1, 0.35)
  lp <- -1 + 0.04 * (bd$age - 75) + 0.8 * bd$prior_gi_bleed_ulcer + 0.5 * bd$cc_osteoprs +
    0.3 * bd$n_inpatient_stays
  bd$ppi <- stats::rbinom(n, 1, stats::plogis(lp))
  bd$treatment <- ifelse(bd$ppi == 1, "PPI", "H2RA")
  bd[c("id", "treatment", "ppi", names(covariate_labels()))]
}
