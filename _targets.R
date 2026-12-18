library(targets)

tar_option_set(
  packages = c("DBI", "dbplyr", "dplyr", "duckdb", "lubridate", "tidyr")
)

tar_source("R")

list(
  tar_target(pipeline_check, hello_pipeline()),

  # Raw CSVs: tracked as files so a re-download triggers a reload.
  tar_target(raw_files, synpuf_raw_paths("data/raw"), format = "file"),
  tar_target(synpuf_db, {
    raw_files
    load_raw("data/raw", "data/synpuf.duckdb")
  }, format = "file"),

  # Code lists (built by scripts/build_codelists.R, committed in inst/codelists/).
  tar_target(codelist_files, list.files("inst/codelists", pattern = "\\.csv$", full.names = TRUE),
             format = "file"),

  # J1: RxNorm status of a random sample of PDE rows (network; cached by targets).
  tar_target(ndc_sample, ndc_sample_status(synpuf_db, n_rows = 2000, seed = 2026)),

  # Protocol Section 4.0 feasibility counts (aggregate only).
  tar_target(feasibility, {
    codelist_files
    feasibility_counts(synpuf_db, "inst/codelists", ndc_sample)
  }),
  tar_target(feasibility_csv, write_feasibility(feasibility, "outputs/feasibility_counts.csv"),
             format = "file"),

  # ---- Analytic cohort (protocol v1.0) --------------------------------------
  # Person-level targets stay in the _targets/ store (git-ignored); only
  # aggregate tables are written to outputs/.
  tar_target(candidates, {
    codelist_files
    cohort_candidates(synpuf_db, "inst/codelists")
  }),
  tar_target(cohort_flow_csv, write_output_csv(cohort_flow_table(candidates), "outputs/cohort_flow.csv"),
             format = "file"),
  tar_target(eligible, select_eligible(candidates)),
  tar_target(covariates, {
    codelist_files
    covariates_db(synpuf_db, "inst/codelists", eligible)
  }),
  tar_target(followup, {
    codelist_files
    followup_db(synpuf_db, "inst/codelists", eligible)
  }),
  tar_target(analytic_cohort, assemble_cohort(eligible, covariates, followup)),

  # Fails the pipeline if any check breaks (incl. counts frozen in protocol Section 7).
  tar_target(cohort_checks, validate_cohort(analytic_cohort, protocol_v1_counts())),
  tar_target(cohort_summary_csv, {
    cohort_checks
    write_output_csv(cohort_summary(analytic_cohort), "outputs/cohort_summary.csv")
  }, format = "file")
)
