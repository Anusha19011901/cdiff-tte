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
             format = "file")
)
