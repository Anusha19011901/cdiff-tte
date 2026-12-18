# Nonparametric bootstrap for the ITT estimates (protocol Section 4.1, step 9).

#' One bootstrap replicate: resample people, refit PS, weights and AJ
#'
#' Everything that was estimated from the data is re-estimated in the resample
#' (spline knots, PS model, marginal P(PPI), weights, cumulative incidence), so
#' the CI reflects the uncertainty of the whole procedure.
#'
#' @param idx Row indices of the resample.
#' @param bd Baseline data ([baseline_data()]).
#' @param crd_list Named list of competing-risk data, rows aligned with `bd`.
#' @return Data frame: outcome, analysis, measure, value.
bootstrap_replicate <- function(idx, bd, crd_list) {
  bdb <- bd[idx, ]
  fit <- fit_ps(bdb)
  w <- iptw_stabilized(bdb$ppi, fit$ps$ps)
  do.call(rbind, lapply(names(crd_list), function(outcome) {
    crd <- crd_list[[outcome]][idx, ]
    rbind(data.frame(outcome = outcome, analysis = "crude", measure = names(itt_estimates(crd)),
                     value = unname(itt_estimates(crd))),
          data.frame(outcome = outcome, analysis = "iptw", measure = names(itt_estimates(crd, w)),
                     value = unname(itt_estimates(crd, w))))
  }))
}

#' Run B bootstrap replicates in parallel with furrr (reproducible seed)
#'
#' furrr's `seed` gives every replicate its own L'Ecuyer-CMRG random stream,
#' so the result is identical whatever the number of workers.
#'
#' @param bd Baseline data.
#' @param crd_list Named list of competing-risk data (any row order).
#' @param B Number of replicates.
#' @param seed Seed for the resampling.
#' @param workers Parallel workers (1 = sequential).
#' @return list(replicates = long data frame with a `rep` column, B, seed,
#'   workers, seconds).
bootstrap_itt <- function(bd, crd_list, B = 500, seed = 2026, workers = 1) {
  crd_list <- lapply(crd_list, function(d) {
    d <- d[match(bd$id, d$id), ]
    if (anyNA(d$id)) stop("Outcome data missing for some baseline ids")
    d
  })
  n <- nrow(bd)
  old <- if (workers > 1) future::plan(future::multisession, workers = workers) else
    future::plan(future::sequential)
  on.exit(future::plan(old), add = TRUE)
  start <- proc.time()[["elapsed"]]
  reps <- furrr::future_map(seq_len(B), function(b) {
    out <- bootstrap_replicate(sample.int(n, n, replace = TRUE), bd, crd_list)
    out$rep <- b
    out
  }, .options = furrr::furrr_options(seed = seed,
                                     globals = c("n", "bd", "crd_list", bootstrap_function_names())))
  seconds <- proc.time()[["elapsed"]] - start
  list(replicates = do.call(rbind, reps), B = B, seed = seed, workers = workers,
       seconds = seconds)
}

#' Functions the bootstrap workers need (exported explicitly to each worker)
bootstrap_function_names <- function() {
  c("bootstrap_replicate", "fit_ps", "ps_design", "spline_knots", "spline_variables",
    "count_variables", "continuous_variables", "covariate_labels", "c_statistic",
    "iptw_stabilized", "itt_estimates", "aj_cuminc", "study_dates")
}

#' Percentile confidence intervals from the bootstrap replicates
#'
#' @param boot Result of [bootstrap_itt()].
#' @param level Confidence level.
#' @return Data frame: outcome, analysis, measure, ci_lower, ci_upper, n_boot.
bootstrap_ci <- function(boot, level = 0.95) {
  r <- boot$replicates
  a <- (1 - level) / 2
  key <- interaction(r$outcome, r$analysis, r$measure, drop = TRUE, lex.order = TRUE)
  out <- do.call(rbind, lapply(split(r, key), function(d) {
    v <- d$value[is.finite(d$value)]
    q <- stats::quantile(v, c(a, 1 - a), names = FALSE, type = 7)
    data.frame(outcome = d$outcome[1], analysis = d$analysis[1], measure = d$measure[1],
               ci_lower = q[1], ci_upper = q[2], n_boot = length(v))
  }))
  rownames(out) <- NULL
  out
}

#' Point estimates (crude and IPTW) for each outcome, joined to bootstrap CIs
#'
#' @param crd_list Named list of competing-risk data with `w`.
#' @param boot Result of [bootstrap_itt()] (NULL = no CIs).
#' @return Data frame: outcome, analysis, measure, estimate, ci_lower, ci_upper,
#'   n_boot.
itt_results_table <- function(crd_list, boot) {
  est <- do.call(rbind, lapply(names(crd_list), function(outcome) {
    d <- crd_list[[outcome]]
    rbind(data.frame(outcome = outcome, analysis = "crude",
                     measure = names(itt_estimates(d)), estimate = unname(itt_estimates(d))),
          data.frame(outcome = outcome, analysis = "iptw",
                     measure = names(itt_estimates(d, d$w)), estimate = unname(itt_estimates(d, d$w))))
  }))
  ci <- bootstrap_ci(boot)
  out <- merge(est, ci, by = c("outcome", "analysis", "measure"), all.x = TRUE, sort = FALSE)
  ord <- c("risk_PPI", "risk_H2RA", "rd", "rr", "death_PPI", "death_H2RA")
  out[order(match(out$outcome, names(crd_list)), out$analysis, match(out$measure, ord)), ]
}

#' Event counts by arm for each outcome (aggregate)
itt_event_counts <- function(crd_list) {
  do.call(rbind, lapply(names(crd_list), function(outcome) {
    d <- crd_list[[outcome]]
    do.call(rbind, lapply(c("PPI", "H2RA"), function(a) {
      k <- d$treatment == a
      data.frame(outcome = outcome, treatment = a, n = sum(k),
                 events = sum(d$status[k] == "event"), deaths = sum(d$status[k] == "death"),
                 censored = sum(d$status[k] == "censored"),
                 censored_at_time_0 = sum(d$status[k] == "censored" & d$time[k] == 0),
                 person_years = sum(d$time[k]) / 365.25)
    }))
  }))
}

#' Write outputs/itt_results.csv: every estimate and CI, plus counts and S4
#'
#' Long format with a `section` column: "estimate" (risks, RD, RR, death risks
#' with bootstrap CIs), "counts" (events by arm), "s4_descriptive".
write_itt_results <- function(results, counts, s4, boot, path) {
  est <- data.frame(section = "estimate", outcome = results$outcome, analysis = results$analysis,
                    measure = results$measure, arm = NA, value = results$estimate,
                    ci_lower = results$ci_lower, ci_upper = results$ci_upper,
                    n_boot = results$n_boot)
  long_counts <- do.call(rbind, lapply(c("n", "events", "deaths", "censored",
                                         "censored_at_time_0", "person_years"), function(m) {
    data.frame(section = "counts", outcome = counts$outcome, analysis = NA, measure = m,
               arm = counts$treatment, value = counts[[m]], ci_lower = NA, ci_upper = NA,
               n_boot = NA)
  }))
  long_s4 <- do.call(rbind, lapply(c("n", "events", "crude_risk_365"), function(m) {
    data.frame(section = "s4_descriptive", outcome = "cdiff_inpatient", analysis = "crude",
               measure = m, arm = s4$treatment, value = s4[[m]], ci_lower = NA, ci_upper = NA,
               n_boot = NA)
  }))
  meta <- data.frame(section = "bootstrap", outcome = NA, analysis = NA,
                     measure = c("replicates", "seed", "workers", "seconds"), arm = NA,
                     value = c(boot$B, boot$seed, boot$workers, round(boot$seconds, 1)),
                     ci_lower = NA, ci_upper = NA, n_boot = NA)
  write_output_csv(rbind(est, long_counts, long_s4, meta), path)
}
