#' DE-SynPUF Sample 1 raw files, by DuckDB table name
#'
#' Carrier claims come in two CSVs (A and B) that are combined into one table.
#'
#' @return A named list: table name -> character vector of CSV file names.
synpuf_files <- function() {
  list(
    bene_2008  = "DE1_0_2008_Beneficiary_Summary_File_Sample_1.csv",
    bene_2009  = "DE1_0_2009_Beneficiary_Summary_File_Sample_1.csv",
    bene_2010  = "DE1_0_2010_Beneficiary_Summary_File_Sample_1.csv",
    inpatient  = "DE1_0_2008_to_2010_Inpatient_Claims_Sample_1.csv",
    outpatient = "DE1_0_2008_to_2010_Outpatient_Claims_Sample_1.csv",
    carrier    = c("DE1_0_2008_to_2010_Carrier_Claims_Sample_1A.csv",
                   "DE1_0_2008_to_2010_Carrier_Claims_Sample_1B.csv"),
    pde        = "DE1_0_2008_to_2010_Prescription_Drug_Events_Sample_1.csv"
  )
}

#' Full paths to the raw CSVs, stopping if any is missing
#'
#' @param raw_dir Folder holding the CSVs. Created if it does not exist.
#' @param files Named list from [synpuf_files()].
#' @return Character vector of existing file paths (for a `format = "file"` target).
synpuf_raw_paths <- function(raw_dir = "data/raw", files = synpuf_files()) {
  dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path(raw_dir, unlist(files, use.names = FALSE))
  missing <- paths[!file.exists(paths)]
  if (length(missing) > 0) {
    stop(
      "Missing raw files (run `bash scripts/download_synpuf.sh`):\n",
      paste0("  ", missing, collapse = "\n"),
      call. = FALSE
    )
  }
  paths
}

#' SQL expression that casts one raw (text) column to its analysis type
#'
#' Dates (YYYYMMDD) become DATE; month counts, days' supply and chronic-condition
#' flags become INTEGER; money amounts and quantities become DOUBLE. Everything
#' else, including all ICD-9, HCPCS and NDC codes, stays text so leading zeros
#' (e.g. "00845") are kept.
#'
#' @param col Column name.
#' @return A SQL expression string ending in `AS "col"`.
column_cast_sql <- function(col) {
  q <- sprintf('"%s"', col)
  txt <- sprintf("NULLIF(trim(%s), '')", q)
  expr <- if (grepl("_DT$", col)) {
    sprintf("CAST(try_strptime(%s, '%%Y%%m%%d') AS DATE)", txt)
  } else if (grepl("_MONS$|^PLAN_CVRG_MOS_NUM$|^DAYS_SUPLY_NUM$|^CLM_UTLZTN_DAY_CNT$", col) ||
             (grepl("^SP_", col) && col != "SP_STATE_CODE")) {
    sprintf("TRY_CAST(%s AS INTEGER)", txt)
  } else if (grepl("_AMT(_[0-9]+)?$|_AM$|^(MEDREIMB|BENRES|PPPYMT)_|^QTY_DSPNSD_NUM$", col)) {
    sprintf("TRY_CAST(%s AS DOUBLE)", txt)
  } else {
    txt
  }
  sprintf('%s AS %s', expr, q)
}

#' Load one table from one or more CSVs into DuckDB (replacing it if present)
#'
#' @param con A DBI connection to DuckDB.
#' @param table Table name.
#' @param paths CSV path(s); several paths are stacked (same columns required).
#' @return Number of rows loaded, invisibly.
load_table <- function(con, table, paths) {
  src <- sprintf(
    "read_csv([%s], header = true, all_varchar = true)",
    paste0("'", normalizePath(paths), "'", collapse = ", ")
  )
  cols <- DBI::dbGetQuery(con, sprintf("DESCRIBE SELECT * FROM %s", src))$column_name
  select_list <- paste(vapply(cols, column_cast_sql, character(1)), collapse = ",\n  ")
  DBI::dbExecute(con, sprintf(
    'CREATE OR REPLACE TABLE "%s" AS SELECT\n  %s\nFROM %s', table, select_list, src
  ))
  invisible(DBI::dbGetQuery(con, sprintf('SELECT count(*) AS n FROM "%s"', table))$n)
}

#' Load all DE-SynPUF CSVs into a DuckDB database file
#'
#' Safe to rerun: each table is replaced. Creates `raw_dir` if missing and stops
#' with a clear message if any CSV is absent.
#'
#' @param raw_dir Folder holding the CSVs.
#' @param db_path DuckDB file to create or update.
#' @param files Named list from [synpuf_files()].
#' @return `db_path` (for a `format = "file"` target).
load_raw <- function(raw_dir = "data/raw", db_path = "data/synpuf.duckdb",
                     files = synpuf_files()) {
  synpuf_raw_paths(raw_dir, files)
  dir.create(dirname(db_path), recursive = TRUE, showWarnings = FALSE)
  con <- DBI::dbConnect(duckdb::duckdb(), db_path)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  for (tbl in names(files)) {
    load_table(con, tbl, file.path(raw_dir, files[[tbl]]))
  }
  db_path
}
