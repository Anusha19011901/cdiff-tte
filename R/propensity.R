# Propensity score: logistic regression of PPI (vs H2RA) on every Section 3
# covariate, with natural cubic splines for age and the count variables
# (protocol Section 4.1, step 3).

#' Knots for a natural cubic spline (Harrell's 4-knot default)
#'
#' Knots sit at the 5th, 35th, 65th and 95th percentiles: the outer two are the
#' boundary knots (the curve is linear beyond them, so a few extreme values
#' can't bend it) and the inner two let the curve bend twice. That is 3 degrees
#' of freedom per variable. Count variables pile up at 0, so percentiles can
#' coincide; duplicates are dropped and, if no interior knot is left, the
#' distinct observed values strictly between the boundaries are used instead
#' (at most 2), so the curve can still tell 0 from 1 from 2.
#'
#' @param x Numeric vector.
#' @param probs Percentiles for the knots (first and last are the boundaries).
#' @return list(boundary = length-2 vector, interior = vector, possibly empty).
spline_knots <- function(x, probs = c(0.05, 0.35, 0.65, 0.95)) {
  q <- unique(stats::quantile(x, probs, names = FALSE, type = 7))
  boundary <- range(q)
  if (boundary[1] == boundary[2]) boundary <- range(x)
  if (boundary[1] == boundary[2]) stop("spline_knots: variable is constant")
  interior <- q[q > boundary[1] & q < boundary[2]]
  if (length(interior) == 0) {
    inside <- sort(unique(x[x > boundary[1] & x < boundary[2]]))
    interior <- utils::head(inside, 2)
  }
  list(boundary = boundary, interior = interior)
}

#' Variables entered as splines in the PS model
spline_variables <- function() c("age", count_variables())

#' Design matrix for the PS model
#'
#' Spline variables are replaced by their natural-spline basis columns
#' (e.g. age_ns1..age_ns3); race enters as indicators with White as the
#' reference; every other covariate enters as is. Building the design once
#' means the hand-coded model and WeightIt fit exactly the same model.
#'
#' @param bd Data frame from [baseline_data()].
#' @param knots Named list of [spline_knots()] results; computed from `bd` if NULL.
#' @return list(design = data frame with `ppi` and the model columns, knots).
ps_design <- function(bd, knots = NULL) {
  sv <- spline_variables()
  if (is.null(knots)) knots <- stats::setNames(lapply(sv, function(v) spline_knots(bd[[v]])), sv)
  design <- data.frame(ppi = bd$ppi)
  for (v in sv) {
    basis <- splines::ns(bd[[v]], knots = knots[[v]]$interior,
                         Boundary.knots = knots[[v]]$boundary)
    for (j in seq_len(ncol(basis))) design[[paste0(v, "_ns", j)]] <- as.numeric(basis[, j])
  }
  other <- setdiff(names(covariate_labels()), c(sv, "race_white"))
  for (v in other) design[[v]] <- bd[[v]]
  list(design = design, knots = knots)
}

#' Concordance (c) statistic, i.e. area under the ROC curve, from ranks
#'
#' @param p Predicted probabilities.
#' @param y 0/1 outcome.
c_statistic <- function(p, y) {
  r <- rank(p)
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' Fit the propensity-score model
#'
#' @param bd Data frame from [baseline_data()].
#' @return list(ps = data frame of id, treatment, ppi, ps; coefficients;
#'   fit = one-row data frame of fit statistics; knots). The glm object itself
#'   is not returned, so nothing person-level travels beyond the ps column.
fit_ps <- function(bd) {
  d <- ps_design(bd)
  fit <- stats::glm(ppi ~ ., family = stats::binomial(), data = d$design)
  if (!fit$converged) stop("PS model did not converge")
  ps <- unname(stats::fitted(fit))
  co <- summary(fit)$coefficients
  coefs <- data.frame(term = rownames(co), estimate = co[, 1], std_error = co[, 2],
                      z = co[, 3], p_value = co[, 4], odds_ratio = exp(co[, 1]))
  rownames(coefs) <- NULL
  list(
    ps = data.frame(id = bd$id, treatment = bd$treatment, ppi = bd$ppi, ps = ps),
    coefficients = coefs,
    fit = data.frame(n = nrow(bd), n_ppi = sum(bd$ppi), n_h2ra = sum(1 - bd$ppi),
                     n_parameters = length(stats::coef(fit)), converged = fit$converged,
                     aic = stats::AIC(fit), null_deviance = fit$null.deviance,
                     residual_deviance = fit$deviance,
                     c_statistic = c_statistic(ps, bd$ppi)),
    knots = d$knots
  )
}

#' Knots as a printable data frame
knots_table <- function(knots) {
  do.call(rbind, lapply(names(knots), function(v) {
    k <- knots[[v]]
    data.frame(variable = v, boundary_lower = k$boundary[1], boundary_upper = k$boundary[2],
               interior = paste(k$interior, collapse = "; "),
               spline_df = length(k$interior) + 1)
  }))
}

#' Write the PS model summary (coefficients, fit statistics, knots); no patient rows
write_ps_model <- function(ps_fit, coef_path, fit_path, knots_path) {
  write_output_csv(ps_fit$coefficients, coef_path)
  write_output_csv(ps_fit$fit, fit_path)
  write_output_csv(knots_table(ps_fit$knots), knots_path)
  c(coef_path, fit_path, knots_path)
}
