# Source every function file in R/ so tests run against the same code the
# pipeline uses. testthat runs helper-*.R files before any test file.
for (f in list.files(test_path("..", "..", "R"), pattern = "\\.[Rr]$", full.names = TRUE)) {
  source(f)
}
