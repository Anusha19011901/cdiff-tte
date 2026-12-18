write_fake_csv <- function(path, df) {
  utils::write.csv(df, path, row.names = FALSE, quote = TRUE)
}

fake_files <- function() {
  list(bene_2008 = "bene.csv", carrier = c("car_a.csv", "car_b.csv"))
}

make_fake_raw <- function(dir) {
  dir.create(dir, showWarnings = FALSE)
  write_fake_csv(file.path(dir, "bene.csv"), data.frame(
    DESYNPUF_ID = c("A1", "B2"),
    BENE_BIRTH_DT = c("19300115", "19451231"),
    BENE_DEATH_DT = c("", "20100704"),
    BENE_HI_CVRAGE_TOT_MONS = c("12", "6"),
    PLAN_CVRG_MOS_NUM = c("12", "00"),
    SP_CHF = c("1", "2"),
    SP_STATE_CODE = c("05", "10"),
    MEDREIMB_IP = c("100.50", "0")
  ))
  for (f in c("car_a.csv", "car_b.csv")) {
    write_fake_csv(file.path(dir, f), data.frame(
      DESYNPUF_ID = "A1", CLM_FROM_DT = "20090301",
      ICD9_DGNS_CD_1 = "00845", LINE_NCH_PMT_AMT_1 = "20"
    ))
  }
}

test_that("column_cast_sql picks the right type from the column name", {
  expect_match(column_cast_sql("CLM_FROM_DT"), "AS DATE")
  expect_match(column_cast_sql("BENE_HI_CVRAGE_TOT_MONS"), "AS INTEGER")
  expect_match(column_cast_sql("PLAN_CVRG_MOS_NUM"), "AS INTEGER")
  expect_match(column_cast_sql("SP_CHF"), "AS INTEGER")
  expect_match(column_cast_sql("LINE_NCH_PMT_AMT_13"), "AS DOUBLE")
  expect_match(column_cast_sql("MEDREIMB_IP"), "AS DOUBLE")
  # codes stay text
  for (col in c("ICD9_DGNS_CD_1", "PROD_SRVC_ID", "HCPCS_CD_1", "SP_STATE_CODE", "DESYNPUF_ID")) {
    expect_no_match(column_cast_sql(col), "CAST")
  }
})

test_that("load_raw loads typed tables, stacks carrier parts and is safe to rerun", {
  dir <- withr::local_tempdir()
  raw <- file.path(dir, "raw")
  make_fake_raw(raw)
  db <- file.path(dir, "test.duckdb")

  expect_equal(load_raw(raw, db, fake_files()), db)
  expect_equal(load_raw(raw, db, fake_files()), db) # rerun replaces, doesn't append

  con <- DBI::dbConnect(duckdb::duckdb(), db, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  bene <- DBI::dbGetQuery(con, "SELECT * FROM bene_2008 ORDER BY DESYNPUF_ID")
  car <- DBI::dbGetQuery(con, "SELECT * FROM carrier")

  expect_equal(nrow(bene), 2)
  expect_equal(nrow(car), 2) # A + B stacked, not doubled by the rerun
  expect_s3_class(bene$BENE_BIRTH_DT, "Date")
  expect_equal(bene$BENE_BIRTH_DT[1], as.Date("1930-01-15"))
  expect_true(is.na(bene$BENE_DEATH_DT[1])) # blank -> NULL
  expect_type(bene$BENE_HI_CVRAGE_TOT_MONS, "integer")
  expect_equal(bene$PLAN_CVRG_MOS_NUM, c(12L, 0L)) # "00" -> 0
  expect_equal(bene$SP_STATE_CODE, c("05", "10")) # leading zero kept
  expect_equal(bene$MEDREIMB_IP, c(100.5, 0))
  expect_equal(car$ICD9_DGNS_CD_1, c("00845", "00845")) # leading zeros kept
})

test_that("synpuf_raw_paths creates the folder and stops on missing files", {
  dir <- file.path(withr::local_tempdir(), "not_yet")
  expect_error(synpuf_raw_paths(dir, fake_files()), "download_synpuf.sh")
  expect_true(dir.exists(dir))
})
