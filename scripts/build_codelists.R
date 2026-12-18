# Build the code lists in inst/codelists/ from public sources.
# Run from the project root:  Rscript scripts/build_codelists.R
# (add --icd9-only to rebuild only the ICD-9 list, without RxNav calls)
#
# NDC lists (PPI, H2RA, antibiotics, oral vancomycin): NLM RxNav REST API
#   (https://rxnav.nlm.nih.gov). For each ingredient: ingredient RxCUI ->
#   all clinical/branded drugs and packs (SCD, SBD, GPCK, BPCK) -> every NDC ever
#   linked to each product (allhistoricalndcs, history=2). Historical NDCs matter
#   because 2008-2010 products are often discontinued now.
# ICD-9 lists: codes and categories fixed by the protocol (J11, J13, J17, NC),
#   each checked against the CMS ICD-9-CM v28 master descriptions (FY2011,
#   effective 2010-10-01), which cover the 2008-2010 claims.
#
# Drug lists are written slim (code, group, ingredient, rxcui). Provenance for
# every drug list: source = NLM RxNav REST API, query path = ingredient name ->
# ingredient RxCUI (rxcui.json, search=2) -> related SCD/SBD/GPCK/BPCK ->
# allhistoricalndcs (history=2); route filters is_systemic_product() for
# antibiotics and is_oral_product() for vancomycin; NDCs linked to unrelated
# products in two groups are dropped (drop_ambiguous_ndcs()).
# Lists committed for protocol v1.0 were built from RxNav on 2026-12-18.
# Look up a product name with https://rxnav.nlm.nih.gov/REST/rxcui/<rxcui>.json
#
# Network calls are throttled to stay well under RxNav's 20 requests/second.

source("R/codelists.R")

out_dir <- "inst/codelists"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
accessed <- format(Sys.Date())
rxnav <- "https://rxnav.nlm.nih.gov/REST"

get_json <- function(url) {
  Sys.sleep(0.08)
  for (i in 1:3) {
    res <- tryCatch(jsonlite::fromJSON(url, simplifyVector = FALSE), error = function(e) e)
    if (!inherits(res, "error")) return(res)
    Sys.sleep(2 * i)
  }
  stop("RxNav request failed: ", url, "\n", conditionMessage(res))
}

ingredient_rxcui <- function(name) {
  ids <- get_json(sprintf("%s/rxcui.json?name=%s&search=2", rxnav, utils::URLencode(name)))$idGroup$rxnormId
  if (length(ids) != 1) stop("Expected one RxCUI for ", name, ", got ", length(ids))
  ids[[1]]
}

ingredient_products <- function(in_rxcui) {
  groups <- get_json(sprintf("%s/rxcui/%s/related.json?tty=SCD+SBD+GPCK+BPCK", rxnav, in_rxcui))$relatedGroup$conceptGroup
  props <- unlist(lapply(groups, function(g) g$conceptProperties), recursive = FALSE)
  if (length(props) == 0) return(data.frame(rxcui = character(), name = character()))
  data.frame(
    rxcui = vapply(props, `[[`, "", "rxcui"),
    name  = vapply(props, `[[`, "", "name")
  )
}

product_ndcs <- function(rxcui) {
  h <- get_json(sprintf("%s/rxcui/%s/allhistoricalndcs.json?history=2", rxnav, rxcui))
  times <- unlist(lapply(h$historicalNdcConcept$historicalNdcTime, `[[`, "ndcTime"), recursive = FALSE)
  unique(unlist(lapply(times, function(t) unlist(t$ndc))))
}

# group -> ingredients, and which product forms to keep
ndc_spec <- list(
  ppi = list(
    ingredients = c("omeprazole", "esomeprazole", "lansoprazole", "dexlansoprazole",
                    "pantoprazole", "rabeprazole"),
    keep = function(name) rep(TRUE, length(name))
  ),
  h2ra = list(
    ingredients = c("famotidine", "ranitidine", "cimetidine", "nizatidine"),
    keep = function(name) rep(TRUE, length(name))
  ),
  antibiotic = list(
    ingredients = c(
      # penicillins
      "amoxicillin", "ampicillin", "penicillin V", "dicloxacillin",
      # cephalosporins
      "cephalexin", "cefadroxil", "cefaclor", "cefprozil", "cefuroxime", "cefdinir",
      "cefpodoxime", "cefixime", "cefditoren", "ceftriaxone",
      # fluoroquinolones
      "ciprofloxacin", "levofloxacin", "moxifloxacin", "ofloxacin", "norfloxacin",
      "gemifloxacin",
      # macrolides, lincosamides
      "azithromycin", "clarithromycin", "erythromycin", "clindamycin",
      # sulfonamides / trimethoprim
      "sulfamethoxazole", "trimethoprim",
      # tetracyclines
      "doxycycline", "minocycline", "tetracycline",
      # others
      "nitrofurantoin", "metronidazole", "linezolid"
    ),
    keep = is_systemic_product
  ),
  oral_vancomycin = list(
    ingredients = "vancomycin",
    keep = is_oral_product
  )
)

icd9_only <- "--icd9-only" %in% commandArgs(trailingOnly = TRUE)

write_list <- function(df, file) {
  utils::write.csv(df, file.path(out_dir, file), row.names = FALSE)
  read_codelist(file.path(out_dir, file))  # validate what was written
  message(sprintf("wrote %-28s %6d rows", file, nrow(df)))
}

ndc_rows <- list()
for (grp in if (icd9_only) character(0) else names(ndc_spec)) {
  spec <- ndc_spec[[grp]]
  for (ing in spec$ingredients) {
    prods <- ingredient_products(ingredient_rxcui(ing))
    prods <- prods[spec$keep(prods$name), , drop = FALSE]
    message(sprintf("%-16s %-16s %4d products", grp, ing, nrow(prods)))
    for (i in seq_len(nrow(prods))) {
      ndcs <- normalize_ndc(product_ndcs(prods$rxcui[i]))
      ndcs <- unique(ndcs[!is.na(ndcs)])
      if (length(ndcs) == 0) next
      ndc_rows[[length(ndc_rows) + 1]] <- data.frame(
        code = ndcs, group = grp, ingredient = ing, rxcui = prods$rxcui[i]
      )
    }
  }
}
if (!icd9_only) {
ndc <- do.call(rbind, ndc_rows)
# An NDC can reach the same group through two ingredients (e.g. amoxicillin/clavulanate
# via amoxicillin only, sulfamethoxazole/trimethoprim via both): keep one row per group.
ndc <- ndc[!duplicated(ndc[c("code", "group")]), ]
# NDCs reused for unrelated products across groups are ambiguous: drop them.
ndc <- drop_ambiguous_ndcs(ndc)
message("dropped ambiguous (reused) NDCs: ", paste(attr(ndc, "dropped"), collapse = ", "))
ndc <- ndc[order(ndc$group, ndc$code), ]

write_list(ndc[ndc$group %in% c("ppi", "h2ra"), ], "ndc_acid_suppression.csv")
write_list(ndc[ndc$group == "antibiotic", ], "ndc_antibiotics.csv")
write_list(ndc[ndc$group == "oral_vancomycin", ], "ndc_oral_vancomycin.csv")
}

# ---- ICD-9-CM --------------------------------------------------------------
cms_url <- "https://www.cms.gov/medicare/coding/icd9providerdiagnosticcodes/downloads/cmsv28_master_descriptions.zip"
tmp <- tempfile(fileext = ".zip")
utils::download.file(cms_url, tmp, mode = "wb", quiet = TRUE)
tmpdir <- tempfile()
utils::unzip(tmp, exdir = tmpdir)
dx_file <- list.files(tmpdir, pattern = "LONG_DX", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)[1]
dx_lines <- readLines(dx_file, warn = FALSE, encoding = "latin1")
cms_dx <- data.frame(code = trimws(substr(dx_lines, 1, 6)), desc = trimws(substr(dx_lines, 7, 400)))

icd9_spec <- data.frame(
  code = c("00845",
           "480", "481", "482", "483", "484", "485", "486",
           "531", "532", "533", "534", "578",
           "366"),
  title = c("Intestinal infection due to Clostridium difficile",
            "Viral pneumonia", "Pneumococcal pneumonia", "Other bacterial pneumonia",
            "Pneumonia due to other specified organism",
            "Pneumonia in infectious diseases classified elsewhere",
            "Bronchopneumonia, organism unspecified", "Pneumonia, organism unspecified",
            "Gastric ulcer", "Duodenal ulcer", "Peptic ulcer, site unspecified",
            "Gastrojejunal ulcer", "Gastrointestinal hemorrhage",
            "Cataract"),
  group = c("cdiff", rep("pneumonia", 7), rep("gi_bleed_ulcer", 5), "cataract"),
  rule = c("protocol J10/J11 (outcome)", rep("protocol J17 (fallback outcome)", 7),
           rep("protocol J13 (covariate)", 5), "protocol S-NC (negative control)")
)
n_billable <- vapply(icd9_spec$code, function(p) sum(startsWith(cms_dx$code, p)), integer(1))
if (any(n_billable == 0)) stop("Not in CMS v28: ", paste(icd9_spec$code[n_billable == 0], collapse = ", "))
icd9 <- data.frame(
  code = icd9_spec$code,
  description = sprintf("%s [%s code; prefix match covers %d billable CMS v28 code(s)]",
                        icd9_spec$title,
                        ifelse(nchar(icd9_spec$code) == 5, "full", "category"),
                        n_billable),
  group = icd9_spec$group,
  source = paste0("ICD-9-CM, ", icd9_spec$rule,
                  "; validated against CMS ICD-9-CM v28 master descriptions (FY2011)"),
  date_accessed = accessed
)
write_list(icd9, "icd9_diagnoses.csv")
