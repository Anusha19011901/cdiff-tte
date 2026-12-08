library(targets)

tar_option_set(
  packages = c("DBI", "dbplyr", "dplyr", "duckdb", "lubridate", "tidyr")
)

tar_source("R")

list(
  tar_target(pipeline_check, hello_pipeline())
)
