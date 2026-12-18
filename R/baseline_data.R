# Blinded baseline data for the propensity-score stage (protocol Section 4.1,
# steps 2-5). Only treatment and the Section 3 covariates are kept: no outcome,
# follow-up or event column can reach the PS model, Table 1, weights or balance,
# so outcomes stay unseen until balance is accepted.

#' Section 3 covariates as they enter Table 1, the PS model and balance checks
#'
#' @return Named character vector: column name -> readable label.
covariate_labels <- function() {
  c(age = "Age (years)",
    female = "Female",
    race_white = "Race: White", race_black = "Race: Black",
    race_hispanic = "Race: Hispanic", race_other = "Race: Other",
    cc_alzhdmta = "Alzheimer's or related dementia", cc_chf = "Heart failure",
    cc_chrnkidn = "Chronic kidney disease", cc_cncr = "Cancer", cc_copd = "COPD",
    cc_depressn = "Depression", cc_diabetes = "Diabetes",
    cc_ischmcht = "Ischemic heart disease", cc_osteoprs = "Osteoporosis",
    cc_ra_oa = "Rheumatoid arthritis or osteoarthritis", cc_strketia = "Stroke or TIA",
    n_inpatient_stays = "Inpatient stays (look-back)",
    n_outpatient_visits = "Outpatient visit days (look-back)",
    n_distinct_drugs = "Distinct drugs (look-back)",
    prior_antibiotic = "Prior antibiotic fill",
    prior_gi_bleed_ulcer = "Prior GI bleed or ulcer",
    index_year_2010 = "Index year 2010")
}

#' Variables summarized as median [IQR] in Table 1 and splined in the PS model
count_variables <- function() c("n_inpatient_stays", "n_outpatient_visits", "n_distinct_drugs")

#' Variables summarized as mean (SD)
continuous_variables <- function() "age"

#' Build the blinded baseline frame from the analytic cohort
#'
#' @param cohort Data frame from [assemble_cohort()].
#' @return Data frame: id, treatment (PPI/H2RA), ppi (1/0) and every
#'   [covariate_labels()] column as numeric. Stops if a covariate is missing,
#'   because a PS model would otherwise drop those people silently.
baseline_data <- function(cohort) {
  race <- cohort$race
  out <- data.frame(
    id = cohort$id,
    treatment = cohort$treatment,
    ppi = as.integer(cohort$treatment == "PPI"),
    age = as.numeric(cohort$age),
    female = as.integer(cohort$sex == "female"),
    race_white = as.integer(race == "white"),
    race_black = as.integer(race == "black"),
    race_hispanic = as.integer(race == "hispanic"),
    race_other = as.integer(race == "other")
  )
  cc <- grep("^cc_", names(covariate_labels()), value = TRUE)
  for (v in c(cc, count_variables(), "prior_antibiotic", "prior_gi_bleed_ulcer")) {
    out[[v]] <- as.numeric(cohort[[v]])
  }
  out$index_year_2010 <- as.integer(cohort$index_year == 2010L)
  out <- out[c("id", "treatment", "ppi", names(covariate_labels()))]

  covs <- names(covariate_labels())
  n_missing <- vapply(out[covs], function(x) sum(is.na(x)), numeric(1))
  if (any(n_missing > 0)) {
    stop("Missing baseline covariates: ",
         paste(sprintf("%s (%d)", covs[n_missing > 0], n_missing[n_missing > 0]), collapse = ", "))
  }
  if (!all(out$treatment %in% c("PPI", "H2RA"))) stop("treatment must be PPI or H2RA")
  out
}
