#' Required columns of the code lists in inst/codelists/
#'
#' Drug (NDC) lists are kept slim; their full provenance (source API, query
#' steps, access date) lives in scripts/build_codelists.R.
#'
#' @param type "icd9" or "ndc".
#' @return Character vector of column names.
codelist_columns <- function(type = c("icd9", "ndc")) {
  switch(match.arg(type),
    icd9 = c("code", "description", "group", "source", "date_accessed"),
    ndc  = c("code", "group", "ingredient", "rxcui")
  )
}

#' Read and validate a code list CSV
#'
#' Codes are read as text so leading zeros survive. Stops if a required column
#' is missing, a code is blank, or a (code, group) pair is duplicated.
#'
#' @param path Path to the CSV.
#' @param type "ndc" for drug lists, "icd9" otherwise; by default inferred
#'   from the file name (files starting "ndc_" are drug lists).
#' @return A data frame with the columns from [codelist_columns()].
read_codelist <- function(path, type = if (startsWith(basename(path), "ndc_")) "ndc" else "icd9") {
  cols <- codelist_columns(type)
  x <- utils::read.csv(path, colClasses = "character", na.strings = character(0))
  missing <- setdiff(cols, names(x))
  if (length(missing) > 0) {
    stop(basename(path), ": missing column(s) ", paste(missing, collapse = ", "), call. = FALSE)
  }
  if (any(trimws(x$code) == "")) {
    stop(basename(path), ": blank code(s)", call. = FALSE)
  }
  if (anyDuplicated(x[c("code", "group")])) {
    stop(basename(path), ": duplicated (code, group) rows", call. = FALSE)
  }
  x[cols]
}

#' Normalize ICD-9-CM codes: drop dots and spaces, upper-case
#'
#' @param x Character vector of codes, e.g. "008.45".
#' @return Character vector, e.g. "00845".
normalize_icd9 <- function(x) {
  toupper(gsub("[^0-9A-Za-z]", "", x))
}

#' Regular expression that matches codes starting with any of the prefixes
#'
#' Used both in R ([match_icd9_prefix()]) and in DuckDB (`regexp_matches()`),
#' so the two give identical answers. Protocol J11: exact match for full codes
#' such as 00845, prefix match for categories such as 480-486.
#'
#' @param prefixes Character vector of normalized code prefixes.
#' @return A single regex string anchored at the start, e.g. "^(480|481)".
icd9_prefix_regex <- function(prefixes) {
  prefixes <- unique(normalize_icd9(prefixes))
  if (length(prefixes) == 0 || any(prefixes == "")) {
    stop("prefixes must be non-empty", call. = FALSE)
  }
  paste0("^(", paste(prefixes, collapse = "|"), ")")
}

#' Does each code start with one of the prefixes?
#'
#' @param codes Character vector of ICD-9 codes (any format; NA allowed).
#' @param prefixes Character vector of prefixes.
#' @return Logical vector; NA codes give FALSE.
match_icd9_prefix <- function(codes, prefixes) {
  out <- grepl(icd9_prefix_regex(prefixes), normalize_icd9(codes))
  out[is.na(codes)] <- FALSE
  out
}

#' Normalize NDCs to 11 digits
#'
#' Strips non-digits. 11-digit values are kept; anything else becomes NA,
#' because a hyphen-less 10-digit NDC cannot be padded unambiguously.
#'
#' @param x Character vector of NDCs.
#' @return Character vector of 11-digit NDCs or NA.
normalize_ndc <- function(x) {
  d <- gsub("[^0-9]", "", x)
  ifelse(nchar(d) == 11, d, NA_character_)
}

#' Is an RxNorm product name a systemic (oral or injectable) form?
#'
#' Used to keep systemic antibiotics and drop topical, eye, ear, vaginal and
#' similar products (protocol J13).
#'
#' @param name RxNorm concept name(s), e.g. "clindamycin 1 % Topical Gel".
#' @return Logical vector.
is_systemic_product <- function(name) {
  local <- "Topical|Ophthalmic|Otic|Vaginal|Rectal|Cream|Ointment|\\bGel\\b|Lotion|Pad\\b|Foam|Shampoo|Irrigation|Inhal|Swab|Implant|Pledget|Periodontal|Dental|Urethral|Mucosal|Nasal"
  systemic <- "Oral|Inject|Intravenous|Intramuscular|Chewable|Tablet|Capsule|Suspension|Granules"
  grepl(systemic, name, ignore.case = TRUE) & !grepl(local, name, ignore.case = TRUE)
}

#' Is an RxNorm product name an oral form?
#'
#' @param name RxNorm concept name(s).
#' @return Logical vector.
is_oral_product <- function(name) {
  grepl("\\bOral\\b|Chewable", name, ignore.case = TRUE) &
    !grepl("Inject|Intravenous", name, ignore.case = TRUE)
}

#' Drop NDCs that RxNorm links to unrelated products in different groups
#'
#' Manufacturers sometimes reuse an NDC, so RxNorm history can link one code to,
#' say, famotidine and later ampicillin. Such codes are ambiguous and are removed
#' from every group. An NDC in two groups through the *same* product (e.g. an
#' H. pylori pack containing a PPI and antibiotics) is a genuine combination
#' and is kept in both.
#'
#' @param ndc Drug code list with `code`, `group` and `rxcui`.
#' @return `ndc` without the ambiguous codes; their codes in attribute "dropped".
drop_ambiguous_ndcs <- function(ndc) {
  rxcui <- ndc$rxcui
  multi <- unique(ndc$code[duplicated(ndc$code)])
  bad <- multi[vapply(multi, function(cd) {
    sets <- split(rxcui[ndc$code == cd], ndc$group[ndc$code == cd])
    length(Reduce(intersect, sets)) == 0
  }, logical(1))]
  out <- ndc[!ndc$code %in% bad, , drop = FALSE]
  attr(out, "dropped") <- bad
  out
}
