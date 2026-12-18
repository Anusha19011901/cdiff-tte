write_codelist <- function(df) {
  path <- withr::local_tempfile(fileext = ".csv", .local_envir = parent.frame())
  utils::write.csv(df, path, row.names = FALSE)
  path
}

good_list <- function() {
  data.frame(code = c("00845", "480"), description = c("C diff", "Viral pneumonia"),
             group = c("cdiff", "pneumonia"), source = "test", date_accessed = "2026-12-18")
}

test_that("read_codelist keeps leading zeros and validates structure", {
  x <- read_codelist(write_codelist(good_list()))
  expect_equal(x$code, c("00845", "480"))
  expect_named(x, codelist_columns())

  expect_error(read_codelist(write_codelist(good_list()[, -2])), "missing column")
  ndc <- data.frame(code = "00186502031", group = "ppi", ingredient = "esomeprazole", rxcui = "606728")
  expect_named(read_codelist(write_codelist(ndc), type = "ndc"), codelist_columns("ndc"))
  expect_error(read_codelist(write_codelist(ndc), type = "icd9"), "missing column")
  blank <- good_list(); blank$code[2] <- " "
  expect_error(read_codelist(write_codelist(blank)), "blank code")
  dup <- rbind(good_list(), good_list()[1, ])
  expect_error(read_codelist(write_codelist(dup)), "duplicated")
})

test_that("ICD-9 prefix matching follows protocol J11", {
  expect_equal(normalize_icd9(c("008.45", " 486 ", "v12.0")), c("00845", "486", "V120"))
  expect_equal(icd9_prefix_regex(c("480", "481")), "^(480|481)")
  expect_error(icd9_prefix_regex(character(0)), "non-empty")

  codes <- c("00845", "008.45", "00841", "4820", "486", "1480", "5780", NA)
  expect_equal(match_icd9_prefix(codes, "00845"),
               c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(match_icd9_prefix(codes, c("480", "482", "486")),
               c(FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE))
})

test_that("the same regex gives the same answer in DuckDB as in R", {
  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  codes <- c("00845", "00841", "4820", "486", "1480", "5310", "578")
  prefixes <- c("00845", "480", "486", "531", "578")
  duckdb::duckdb_register(con, "codes", data.frame(code = codes))
  in_db <- DBI::dbGetQuery(con, sprintf(
    "SELECT code, regexp_matches(code, '%s') AS hit FROM codes", icd9_prefix_regex(prefixes)
  ))
  expect_equal(in_db$hit[match(codes, in_db$code)], match_icd9_prefix(codes, prefixes))
})

test_that("normalize_ndc keeps 11-digit codes only", {
  expect_equal(normalize_ndc(c("00186-5020-31", "00186502031", "12345", NA)),
               c("00186502031", "00186502031", NA, NA))
})

test_that("route filters keep systemic/oral forms and drop local ones", {
  expect_true(is_systemic_product("clindamycin 300 MG Oral Capsule"))
  expect_true(is_systemic_product("ceftriaxone 1000 MG Injection"))
  expect_false(is_systemic_product("clindamycin 1 % Topical Gel"))
  expect_false(is_systemic_product("metronidazole 0.75 % Vaginal Gel"))
  expect_false(is_systemic_product("erythromycin 5 MG/GM Ophthalmic Ointment"))
  expect_false(is_systemic_product("minocycline 1 MG Periodontal Powder"))

  expect_true(is_oral_product("vancomycin 125 MG Oral Capsule"))
  expect_true(is_oral_product("vancomycin 25 MG/ML Oral Solution"))
  expect_false(is_oral_product("vancomycin 1000 MG Injection"))
})

test_that("drop_ambiguous_ndcs removes reused NDCs but keeps combination packs", {
  ndc <- data.frame(
    code = c("11111111111", "11111111111", "22222222222", "22222222222", "33333333333"),
    group = c("h2ra", "antibiotic", "ppi", "antibiotic", "ppi"),
    ingredient = c("famotidine", "ampicillin", "lansoprazole", "amoxicillin", "omeprazole"),
    rxcui = c("1", "2", "9", "9", "3")
  )
  out <- drop_ambiguous_ndcs(ndc)
  expect_equal(attr(out, "dropped"), "11111111111")
  expect_equal(sort(unique(out$code)), c("22222222222", "33333333333"))
  expect_equal(sum(out$code == "22222222222"), 2)
})

test_that("committed code lists are valid", {
  dir <- test_path("..", "..", "inst", "codelists")
  files <- list.files(dir, pattern = "\\.csv$", full.names = TRUE)
  expect_setequal(basename(files), c("icd9_diagnoses.csv", "ndc_acid_suppression.csv",
                                     "ndc_antibiotics.csv", "ndc_oral_vancomycin.csv"))
  for (f in files) {
    x <- read_codelist(f)
    expect_gt(nrow(x), 0)
    if (startsWith(basename(f), "ndc_")) {
      expect_named(x, codelist_columns("ndc"))
      expect_true(all(grepl("^[0-9]{11}$", x$code)))
      expect_true(all(grepl("^[0-9]+$", x$rxcui)))
    }
  }
  icd <- read_codelist(file.path(dir, "icd9_diagnoses.csv"))
  expect_setequal(unique(icd$group), c("cdiff", "pneumonia", "gi_bleed_ulcer", "cataract"))
})

test_that("wilson_ci brackets the estimate", {
  ci <- wilson_ci(50, 100)
  expect_lt(ci[1], 0.5)
  expect_gt(ci[2], 0.5)
  expect_equal(round(ci, 3), c(0.404, 0.596))
})

test_that("ndc_sample_status samples rows and uses the supplied fetcher", {
  db <- file.path(withr::local_tempdir(), "s.duckdb")
  con <- DBI::dbConnect(duckdb::duckdb(), db)
  DBI::dbWriteTable(con, "pde", data.frame(PROD_SRVC_ID = rep(c("00000000001", "00000000002"), 50)))
  DBI::dbDisconnect(con, shutdown = TRUE)

  calls <- 0
  stub <- function(ndc) { calls <<- calls + 1; if (ndc == "00000000001") "ACTIVE" else "UNKNOWN" }
  s <- ndc_sample_status(db, n_rows = 20, seed = 1, fetch = stub)
  expect_equal(nrow(s), 20)
  expect_named(s, c("ndc", "status"))
  expect_lte(calls, 2) # one lookup per distinct NDC
  expect_true(all(s$status[s$ndc == "00000000001"] == "ACTIVE"))
})
