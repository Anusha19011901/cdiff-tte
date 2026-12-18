# Builders for tiny fake DE-SynPUF databases used by the cohort, covariate and
# outcome tests. All patients are made up.

fake_ndc <- list(ppi = "11111111111", ppi2 = "11111111112", h2ra = "22222222222",
                 vanc = "33333333333", abx = "44444444444", pack = "55555555555",
                 other = "99999999999")

#' One fake beneficiary across 2008-2010. Vectors of length 3 are per year.
fake_person <- function(id, birth = "1935-01-01", death = NA, sex = "2", race = "1",
                        a = c(12, 12, 12), b = c(12, 12, 12), d = c(12, 12, 12),
                        hmo = c(0, 0, 0), chf = c(2, 2, 2), in_year = c(TRUE, TRUE, TRUE)) {
  data.frame(id = id, yr = 2008:2010, birth = as.Date(birth), death = as.Date(death),
             sex = sex, race = race, a = as.integer(a), b = as.integer(b), d = as.integer(d),
             hmo = as.integer(hmo), chf = as.integer(chf), in_year = in_year)
}

#' Fills: data frame from vectors (id, date, ndc), with 30 days' supply
fake_fills <- function(id, date, ndc) {
  data.frame(DESYNPUF_ID = id, SRVC_DT = as.Date(date), PROD_SRVC_ID = ndc,
             DAYS_SUPLY_NUM = 30L, PDE_ID = paste0("pde", seq_along(id)))
}

#' Diagnosis claims: one row per (id, date, field, code); clm_id optional
fake_dx <- function(id, date, code, field = "ICD9_DGNS_CD_1", clm_id = NULL) {
  data.frame(id = id, date = as.Date(date), field = field, code = code,
             clm_id = if (is.null(clm_id)) paste0("c", seq_along(id)) else clm_id)
}

claims_table <- function(table, dx) {
  cols <- dx_columns()[[table]]
  if (is.null(dx) || nrow(dx) == 0) {
    dx <- data.frame(id = character(), date = as.Date(character()), field = character(),
                     code = character(), clm_id = character())
  }
  df <- data.frame(DESYNPUF_ID = dx$id, CLM_ID = dx$clm_id, CLM_FROM_DT = dx$date)
  for (cl in cols) df[[cl]] <- rep(NA_character_, nrow(dx))
  for (i in seq_len(nrow(dx))) df[i, dx$field[i]] <- dx$code[i]
  df
}

#' Write a fake database and code lists; return paths
make_fake_synpuf <- function(people, pde = NULL, inpatient = NULL, outpatient = NULL,
                             carrier = NULL, dir = withr::local_tempdir(.local_envir = parent.frame())) {
  people <- do.call(rbind, people)
  db <- file.path(dir, "fake.duckdb")
  con <- DBI::dbConnect(duckdb::duckdb(), db)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  for (y in 2008:2010) {
    p <- people[people$yr == y & people$in_year, ]
    bene <- data.frame(
      DESYNPUF_ID = p$id, BENE_BIRTH_DT = p$birth, BENE_DEATH_DT = p$death,
      BENE_SEX_IDENT_CD = p$sex, BENE_RACE_CD = p$race,
      BENE_HI_CVRAGE_TOT_MONS = p$a, BENE_SMI_CVRAGE_TOT_MONS = p$b,
      PLAN_CVRG_MOS_NUM = p$d, BENE_HMO_CVRAGE_TOT_MONS = p$hmo
    )
    for (f in chronic_flag_columns()) bene[[f]] <- 2L
    bene$SP_CHF <- p$chf
    DBI::dbWriteTable(con, paste0("bene_", y), bene)
  }
  if (is.null(pde)) pde <- fake_fills(character(), character(), character())
  DBI::dbWriteTable(con, "pde", pde)
  DBI::dbWriteTable(con, "inpatient", claims_table("inpatient", inpatient))
  DBI::dbWriteTable(con, "outpatient", claims_table("outpatient", outpatient))
  DBI::dbWriteTable(con, "carrier", claims_table("carrier", carrier))

  cl_dir <- file.path(dir, "codelists")
  dir.create(cl_dir)
  drug <- function(code, group, ingredient, rxcui) {
    data.frame(code = code, group = group, ingredient = ingredient, rxcui = rxcui)
  }
  utils::write.csv(rbind(drug(fake_ndc$ppi, "ppi", "omeprazole", "1"),
                         drug(fake_ndc$ppi2, "ppi", "omeprazole", "2"),
                         drug(fake_ndc$h2ra, "h2ra", "famotidine", "3"),
                         drug(fake_ndc$pack, "ppi", "lansoprazole", "9")),
                   file.path(cl_dir, "ndc_acid_suppression.csv"), row.names = FALSE)
  utils::write.csv(rbind(drug(fake_ndc$abx, "antibiotic", "amoxicillin", "4"),
                         drug(fake_ndc$pack, "antibiotic", "amoxicillin", "9")),
                   file.path(cl_dir, "ndc_antibiotics.csv"), row.names = FALSE)
  utils::write.csv(drug(fake_ndc$vanc, "oral_vancomycin", "vancomycin", "5"),
                   file.path(cl_dir, "ndc_oral_vancomycin.csv"), row.names = FALSE)
  icd <- function(code, group) data.frame(code = code, description = "fake", group = group,
                                          source = "test", date_accessed = "2026-12-18")
  utils::write.csv(rbind(icd("00845", "cdiff"), icd("482", "pneumonia"), icd("486", "pneumonia"),
                         icd("531", "gi_bleed_ulcer"), icd("578", "gi_bleed_ulcer"),
                         icd("366", "cataract")),
                   file.path(cl_dir, "icd9_diagnoses.csv"), row.names = FALSE)
  list(db = db, codelists = cl_dir)
}

#' Run the cohort pipeline steps on a fake database
run_fake_cohort <- function(paths) {
  cand <- cohort_candidates(paths$db, paths$codelists)
  elig <- select_eligible(cand)
  cov <- covariates_db(paths$db, paths$codelists, elig)
  fu <- followup_db(paths$db, paths$codelists, elig)
  list(cand = cand, eligible = elig, covariates = cov, followup = fu,
       cohort = assemble_cohort(elig, cov, fu), steps = eligibility_steps(cand))
}

#' Which eligibility step removed each candidate ("eligible" if none)
first_failed_step <- function(res) {
  steps <- res$steps
  out <- rep("eligible", nrow(res$cand))
  for (s in rev(names(steps))) out[!steps[[s]]] <- s
  stats::setNames(out, res$cand$id)
}
