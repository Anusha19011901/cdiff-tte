# Covariate balance after weighting (protocol Section 4.1, step 5).

#' Unweighted and weighted SMDs for every covariate, cross-checked with cobalt
#'
#' SMDs are computed by hand with [smd()] and again with cobalt::bal.tab
#' (s.d.denom = "pooled", binary = "std"); the two must agree to 1e-6.
#'
#' @param bd Data frame from [baseline_data()].
#' @param wdf Result of [cohort_weights()] (same row order as `bd`).
#' @param threshold Balance target for |SMD|.
#' @return Data frame: variable, label, smd_unweighted, smd_weighted,
#'   cobalt_smd_weighted, balanced.
balance_table <- function(bd, wdf, threshold = 0.1) {
  stopifnot(identical(bd$id, wdf$id))
  labs <- covariate_labels()
  vars <- names(labs)
  out <- data.frame(
    variable = vars, label = unname(labs),
    smd_unweighted = vapply(vars, function(v) smd(bd[[v]], bd$ppi), numeric(1)),
    smd_weighted = vapply(vars, function(v) smd(bd[[v]], bd$ppi, wdf$w), numeric(1))
  )
  bt <- cobalt::bal.tab(bd[vars], treat = bd$ppi, weights = wdf$w, method = "weighting",
                        s.d.denom = "pooled", binary = "std", continuous = "std", un = TRUE)
  cb <- bt$Balance
  out$cobalt_smd_unweighted <- cb[vars, "Diff.Un"]
  out$cobalt_smd_weighted <- cb[vars, "Diff.Adj"]
  gap <- max(abs(c(out$smd_weighted - out$cobalt_smd_weighted,
                   out$smd_unweighted - out$cobalt_smd_unweighted)))
  if (gap > 1e-6) stop(sprintf("Hand-coded SMDs differ from cobalt by up to %.3g", gap))
  out$balanced <- abs(out$smd_weighted) < threshold
  rownames(out) <- NULL
  out
}

#' Love plot (cobalt) of absolute SMDs before and after weighting
#'
#' @return The file path.
plot_love <- function(bd, wdf, path, threshold = 0.1) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  labs <- covariate_labels()
  p <- cobalt::love.plot(bd[names(labs)], treat = bd$ppi, weights = wdf$w,
                         method = "weighting", s.d.denom = "pooled", binary = "std",
                         continuous = "std", abs = TRUE, thresholds = c(m = threshold),
                         var.names = as.list(labs), var.order = "unadjusted",
                         sample.names = c("Unweighted", "IPTW (stabilized)"),
                         colors = c("#d1821e", "#1b6ca8"), shapes = c("circle", "triangle"),
                         title = "Covariate balance, PPI vs H2RA")
  ggplot2::ggsave(path, p, width = 7.5, height = 7, dpi = 150, bg = "white")
  path
}

#' Balance gate: stop the pipeline if any |SMD| >= threshold after weighting
#'
#' Later steps (outcome estimation) depend on this target, so outcomes are
#' never computed while balance fails.
check_balance <- function(bal) {
  if (!all(bal$balanced)) {
    bad <- bal[!bal$balanced, ]
    stop("Balance not met (|weighted SMD| >= 0.1): ",
         paste(sprintf("%s %.3f", bad$variable, bad$smd_weighted), collapse = ", "))
  }
  data.frame(n_covariates = nrow(bal), max_abs_smd_weighted = max(abs(bal$smd_weighted)),
             passed = TRUE)
}
