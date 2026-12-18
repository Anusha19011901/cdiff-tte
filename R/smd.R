# Standardized mean difference (SMD), written by hand.

#' Standardized mean difference, PPI minus H2RA
#'
#' Numerator: (weighted) mean in the treated minus (weighted) mean in the
#' comparators. Denominator: the pooled SD from the *unweighted* sample,
#' sqrt((s1^2 + s0^2) / 2), so weighting changes only the numerator and the
#' weighted and unweighted SMDs are on the same scale. For a 0/1 variable the
#' group variance is p(1 - p); otherwise the usual n - 1 sample variance. These
#' are cobalt's defaults (s.d.denom = "pooled", binary = "std").
#'
#' @param x Numeric covariate.
#' @param treat 0/1 treatment indicator (1 = PPI).
#' @param w Optional weights (default all 1).
#' @return A single number.
smd <- function(x, treat, w = NULL) {
  stopifnot(length(x) == length(treat), all(treat %in% c(0, 1)))
  if (is.null(w)) w <- rep(1, length(x))
  binary <- all(x %in% c(0, 1))
  grp_var <- function(v) if (binary) mean(v) * (1 - mean(v)) else stats::var(v)
  denom <- sqrt((grp_var(x[treat == 1]) + grp_var(x[treat == 0])) / 2)
  diff <- stats::weighted.mean(x[treat == 1], w[treat == 1]) -
    stats::weighted.mean(x[treat == 0], w[treat == 0])
  if (denom == 0) return(if (diff == 0) 0 else Inf)
  diff / denom
}
