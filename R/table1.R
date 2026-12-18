# Table 1: baseline characteristics by arm, unweighted and IPTW-weighted
# (protocol Section 4.1, step 2).

#' Weighted quantile: smallest x whose cumulative weight share reaches p
#'
#' With equal weights this is the type-1 (inverse empirical CDF) quantile.
weighted_quantile <- function(x, w, probs) {
  o <- order(x)
  x <- x[o]
  cw <- cumsum(w[o]) / sum(w)
  vapply(probs, function(p) x[which(cw >= p - 1e-12)[1]], numeric(1))
}

#' Table 1 by arm with SMDs
#'
#' Binary variables: n (%). Age: mean (SD). Counts (skewed, most people at or
#' near 0 for inpatient stays): median [IQR]. Without weights, quantiles are
#' the usual type-7 ones and the last column is `smd`. With weights, every
#' statistic is weighted (n = sum of weights, weighted mean and SD, weighted
#' quantiles) and both `smd_unweighted` and `smd_weighted` are shown.
#'
#' @param bd Data frame from [baseline_data()].
#' @param w Optional weights in the row order of `bd` (e.g. stabilized IPTW).
#' @return Data frame: variable, label, statistic, PPI, H2RA, then the SMD column(s).
table1_by_arm <- function(bd, w = NULL) {
  arms <- c("PPI", "H2RA")
  labs <- covariate_labels()
  weighted <- !is.null(w)
  if (!weighted) w <- rep(1, nrow(bd))
  stopifnot(length(w) == nrow(bd))
  big <- function(x) format(round(x), big.mark = ",", trim = TRUE)
  fmt_binary <- function(x, w) sprintf("%s (%.1f%%)", big(sum(w * x)), 100 * stats::weighted.mean(x, w))
  fmt_mean <- function(x, w) {
    m <- stats::weighted.mean(x, w)
    s <- if (weighted) sqrt(sum(w * (x - m)^2) / sum(w)) else stats::sd(x)
    sprintf("%.1f (%.1f)", m, s)
  }
  fmt_median <- function(x, w) {
    q <- if (weighted) weighted_quantile(x, w, c(0.25, 0.5, 0.75)) else
      stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE, type = 7)
    sprintf("%g [%g, %g]", q[2], q[1], q[3])
  }
  rows <- lapply(names(labs), function(v) {
    x <- bd[[v]]
    type <- if (v %in% continuous_variables()) "mean (SD)" else
      if (v %in% count_variables()) "median [IQR]" else "n (%)"
    f <- switch(type, "mean (SD)" = fmt_mean, "median [IQR]" = fmt_median, "n (%)" = fmt_binary)
    p <- bd$treatment == "PPI"
    h <- bd$treatment == "H2RA"
    data.frame(variable = v, label = unname(labs[v]), statistic = type,
               PPI = f(x[p], w[p]), H2RA = f(x[h], w[h]),
               smd_unweighted = round(smd(x, bd$ppi), 3),
               smd_weighted = round(smd(x, bd$ppi, w), 3))
  })
  n_row <- data.frame(variable = "n", label = if (weighted) "People (sum of weights)" else "People",
                      statistic = "n", PPI = big(sum(w[bd$treatment == "PPI"])),
                      H2RA = big(sum(w[bd$treatment == "H2RA"])),
                      smd_unweighted = NA, smd_weighted = NA)
  out <- do.call(rbind, c(list(n_row), rows))
  rownames(out) <- NULL
  if (weighted) {
    out[c("variable", "label", "statistic", arms, "smd_unweighted", "smd_weighted")]
  } else {
    out$smd <- out$smd_unweighted
    out[c("variable", "label", "statistic", arms, "smd")]
  }
}

#' Write Table 1 as CSV and as a standalone HTML table
#'
#' @param tab Data frame from [table1_by_arm()] (weighted or not).
#' @return The two file paths (for a targets file target).
write_table1 <- function(tab, csv_path, html_path) {
  write_output_csv(tab, csv_path)
  weighted <- "smd_weighted" %in% names(tab)
  smd_cols <- if (weighted) c("smd_unweighted", "smd_weighted") else "smd"
  show <- tab[c("label", "statistic", "PPI", "H2RA", smd_cols)]
  for (s in smd_cols) show[[s]] <- ifelse(is.na(show[[s]]), "", sprintf("%.3f", show[[s]]))
  names(show) <- c("Characteristic", "Statistic", "PPI", "H2RA",
                   if (weighted) c("SMD (unweighted)", "SMD (weighted)") else "SMD (unweighted)")
  caption <- if (weighted) {
    "Table 1b. Baseline characteristics of PPI and H2RA initiators, weighted by stabilized IPTW"
  } else {
    "Table 1. Baseline characteristics of PPI and H2RA initiators (unweighted)"
  }
  body <- knitr::kable(show, format = "html", align = paste0("ll", strrep("r", ncol(show) - 2)),
                       escape = TRUE, caption = caption)
  note <- if (weighted) {
    "Weighted columns: n = sum of weights; weighted mean (SD); weighted median [IQR]; weighted n (%)."
  } else ""
  html <- c("<!DOCTYPE html>", "<html><head><meta charset=\"utf-8\"><title>Table 1</title>",
            "<style>body{font-family:sans-serif;margin:2em}table{border-collapse:collapse}",
            "th,td{padding:4px 10px;border-bottom:1px solid #ddd}caption{font-weight:bold;text-align:left;margin-bottom:.5em}</style>",
            "</head><body>", body,
            "<p>SMD = PPI minus H2RA, divided by the pooled unweighted SD. |SMD| &lt; 0.1 is the balance target.",
            note,
            "Look-back = 365 days ending the day before index. DE-SynPUF is synthetic data.</p>",
            "</body></html>")
  dir.create(dirname(html_path), recursive = TRUE, showWarnings = FALSE)
  writeLines(html, html_path)
  c(csv_path, html_path)
}
