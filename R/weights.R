# Stabilized inverse probability of treatment weights (IPTW), written by hand
# (protocol Section 4.1, step 4), and the check against WeightIt.

#' Stabilized IPTW: P(A = a) / P(A = a | L)
#'
#' The unstabilized weight 1 / P(A = a | L) makes a pseudo-population where
#' treatment is unrelated to L. Multiplying by the marginal P(A = a) keeps that
#' property but brings the mean weight in each arm close to 1 and the weighted
#' sample size close to the real one, so extreme weights inflate variance less.
#'
#' @param treat 0/1 treatment (1 = PPI).
#' @param ps P(PPI | L) for each person, strictly between 0 and 1.
#' @param p_treat Marginal P(PPI); defaults to the sample share treated.
#' @return Numeric vector of weights.
iptw_stabilized <- function(treat, ps, p_treat = mean(treat)) {
  if (length(treat) != length(ps)) stop("treat and ps must have the same length")
  if (!all(treat %in% c(0, 1))) stop("treat must be 0/1")
  if (anyNA(ps) || any(ps <= 0 | ps >= 1)) stop("ps must be strictly between 0 and 1")
  ifelse(treat == 1, p_treat / ps, (1 - p_treat) / (1 - ps))
}

#' Weights for the cohort, from the fitted PS
#'
#' @param ps_fit Result of [fit_ps()].
#' @return Data frame: id, treatment, ppi, ps, w.
cohort_weights <- function(ps_fit) {
  out <- ps_fit$ps
  out$w <- iptw_stabilized(out$ppi, out$ps)
  out
}

#' Kish effective sample size
ess <- function(w) sum(w)^2 / sum(w^2)

#' Weight distribution by arm (aggregate only)
weight_summary <- function(wdf) {
  groups <- list(all = rep(TRUE, nrow(wdf)), PPI = wdf$treatment == "PPI",
                 H2RA = wdf$treatment == "H2RA")
  do.call(rbind, lapply(names(groups), function(g) {
    w <- wdf$w[groups[[g]]]
    q <- stats::quantile(w, c(0.01, 0.5, 0.99), names = FALSE)
    data.frame(arm = g, n = length(w), min = min(w), p01 = q[1], mean = mean(w),
               median = q[2], p99 = q[3], max = max(w), sum = sum(w),
               effective_n = ess(w))
  }))
}

#' Compare the hand-coded weights with WeightIt on the same model; stop if they differ
#'
#' WeightIt refits the same logistic model on the same design matrix
#' ([ps_design()] with the same knots), with estimand = "ATE" and
#' stabilize = TRUE.
#'
#' @param bd Data frame from [baseline_data()].
#' @param ps_fit Result of [fit_ps()].
#' @param wdf Result of [cohort_weights()].
#' @param tol Largest allowed absolute difference (1e-6 = 6 decimal places).
#' @return One-row data frame of the comparison.
check_weights_weightit <- function(bd, ps_fit, wdf, tol = 1e-6) {
  d <- ps_design(bd, ps_fit$knots)$design
  wit <- WeightIt::weightit(ppi ~ ., data = d, method = "glm", estimand = "ATE",
                            stabilize = TRUE)
  diff_w <- max(abs(wit$weights - wdf$w))
  diff_ps <- max(abs(wit$ps - wdf$ps))
  res <- data.frame(n = nrow(d), max_abs_diff_weights = diff_w, max_abs_diff_ps = diff_ps,
                    tolerance = tol, passed = diff_w < tol && diff_ps < tol)
  if (!res$passed) {
    stop(sprintf("Hand-coded IPTW differ from WeightIt: max |diff| weights %.3g, ps %.3g",
                 diff_w, diff_ps))
  }
  res
}
