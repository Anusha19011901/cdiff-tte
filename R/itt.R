# Intention-to-treat (initiator) analysis: weighted cumulative incidence with
# death as a competing event (protocol Section 4.1, steps 6-7).

#' Competing-risk data for one outcome
#'
#' Follow-up ends at the earliest of: the outcome, death, or censoring
#' (coverage loss or HMO start, 31 Dec 2010, day 365). Ties: the outcome beats
#' death, and both beat censoring (decision C2). For C. diff this reproduces
#' `end_of_followup` and `event_type` exactly. Other outcomes (cataract,
#' inpatient-only C. diff) get their own follow-up: C. diff does not end it.
#'
#' Time = days from index to the end of follow-up. People indexed on the last
#' day of data have time 0 and are censored at 0: they are in the cohort (and
#' the weights), but are never at risk on day 1 or later, so they contribute
#' nothing to any event-time risk set.
#'
#' @param cohort Analytic cohort ([assemble_cohort()]).
#' @param event_col Column holding the outcome date (NA = no event).
#' @return Data frame: id, treatment, time (days), status (factor with levels
#'   censored, event, death).
competing_risk_data <- function(cohort, event_col = "c_diff_date_raw") {
  idx <- cohort$index_date
  cens <- pmin(cohort$coverage_end_date, cohort$end_of_data, idx + study_dates()$followup,
               na.rm = TRUE)
  ev <- cohort[[event_col]]
  death <- cohort$death_date
  end <- pmin(ev, death, cens, na.rm = TRUE)
  at_end <- function(x) !is.na(x) & x == end
  status <- ifelse(at_end(ev), "event", ifelse(at_end(death), "death", "censored"))
  data.frame(id = cohort$id, treatment = cohort$treatment,
             time = as.numeric(end - idx),
             status = factor(status, levels = c("censored", "event", "death")))
}

#' Weighted Aalen-Johansen cumulative incidence, written by hand
#'
#' At each distinct event time t (in increasing order):
#'   n(t)  = weighted number still at risk (time >= t; people censored at t are
#'           still at risk at t),
#'   d1(t) = weighted outcome events at t, d2(t) = weighted deaths at t,
#'   CIF1(t) = CIF1(t-) + S(t-) * d1(t) / n(t),
#'   S(t)    = S(t-) * (1 - (d1(t) + d2(t)) / n(t)),
#' where S is the probability of having had neither event.
#'
#' @param time Follow-up time (days).
#' @param status Factor or character: "censored", "event", "death".
#' @param w Weights (default 1).
#' @param at Times at which to report.
#' @return Data frame: time, cif_event, cif_death, event_free.
aj_cuminc <- function(time, status, w = NULL, at = study_dates()$followup) {
  status <- as.character(status)
  if (is.null(w)) w <- rep(1, length(time))
  stopifnot(length(status) == length(time), length(w) == length(time),
            all(status %in% c("censored", "event", "death")), all(time >= 0))
  ev_times <- sort(unique(time[status != "censored"]))
  # Weighted at-risk totals and event counts at each event time
  o <- order(time)
  t_sorted <- time[o]
  w_sorted <- w[o]
  at_risk <- rev(cumsum(rev(w_sorted)))  # weight with time >= t_sorted[i]
  first_pos <- match(ev_times, t_sorted)
  n <- at_risk[first_pos]
  d1 <- vapply(ev_times, function(t) sum(w[time == t & status == "event"]), numeric(1))
  d2 <- vapply(ev_times, function(t) sum(w[time == t & status == "death"]), numeric(1))
  s_before <- cumprod(c(1, 1 - (d1 + d2) / n))[seq_along(ev_times)]
  cif1 <- cumsum(s_before * d1 / n)
  cif2 <- cumsum(s_before * d2 / n)
  surv <- s_before * (1 - (d1 + d2) / n)
  # Step functions: value at the last event time <= t; before the first event
  # time the CIFs are 0 and event-free survival is 1.
  k <- findInterval(at, ev_times)
  pick <- function(x, before) ifelse(k == 0, before, c(before, x)[k + 1])
  data.frame(time = at, cif_event = pick(cif1, 0), cif_death = pick(cif2, 0),
             event_free = pick(surv, 1))
}

#' Weighted Aalen-Johansen with survival::survfit (multi-state)
#'
#' @param crd Data from [competing_risk_data()], with a `w` column.
#' @return The survfit object, strata by treatment.
aj_survfit <- function(crd) {
  survival::survfit(survival::Surv(time, status) ~ treatment, data = crd,
                    weights = crd$w, id = crd$id)
}

#' Cumulative incidence from a survfit object at given times, by arm
aj_survfit_at <- function(fit, at = study_dates()$followup) {
  s <- summary(fit, times = at, extend = TRUE)
  arm <- sub("^treatment=", "", as.character(s$strata))
  data.frame(treatment = arm, time = s$time,
             cif_event = s$pstate[, which(s$states == "event")],
             cif_death = s$pstate[, which(s$states == "death")])
}

#' Risks at day 365 by arm plus risk difference and ratio (PPI vs H2RA)
#'
#' @param crd Data from [competing_risk_data()].
#' @param w Weights (NULL = crude).
#' @return Named numeric vector: risk_PPI, risk_H2RA, rd, rr, death_PPI, death_H2RA.
itt_estimates <- function(crd, w = NULL, at = study_dates()$followup) {
  if (is.null(w)) w <- rep(1, nrow(crd))
  arm <- function(a) {
    k <- crd$treatment == a
    aj_cuminc(crd$time[k], crd$status[k], w[k], at)
  }
  p <- arm("PPI")
  h <- arm("H2RA")
  c(risk_PPI = p$cif_event, risk_H2RA = h$cif_event,
    rd = p$cif_event - h$cif_event, rr = p$cif_event / h$cif_event,
    death_PPI = p$cif_death, death_H2RA = h$cif_death)
}

#' Outcome data for the ITT analysis, built only after balance is accepted
#'
#' @param cohort Analytic cohort.
#' @param wdf Weights from [cohort_weights()].
#' @param gate Result of [check_balance()]; must have passed.
#' @return list of competing-risk data frames (each with w), one per outcome.
itt_outcome_data <- function(cohort, wdf, gate) {
  if (!isTRUE(gate$passed)) stop("Balance gate not passed: outcomes stay blinded")
  outcomes <- c(cdiff = "c_diff_date_raw", cataract = "cataract_date",
                cdiff_inpatient = "c_diff_inpatient_date")
  lapply(outcomes, function(col) {
    crd <- competing_risk_data(cohort, col)
    crd$w <- wdf$w[match(crd$id, wdf$id)]
    if (anyNA(crd$w)) stop("Missing weights for some people")
    crd
  })
}

#' Pipeline check: the generic C. diff data reproduce the cohort follow-up, and
#' the hand-coded AJ matches survfit at day 365 to 1e-6 (crude and weighted)
#'
#' @return Data frame of checks; stops if any fails.
check_itt <- function(cohort, crd_list, tol = 1e-6) {
  crd <- crd_list$cdiff
  m <- match(cohort$id, crd$id)
  same_fu <- all(crd$time[m] == as.numeric(cohort$end_of_followup - cohort$index_date)) &&
    all(ifelse(cohort$event_type == "cdiff", "event", cohort$event_type) == as.character(crd$status[m]))
  rows <- list(data.frame(check = "cdiff_followup_matches_cohort", max_abs_diff = NA,
                          passed = same_fu))
  for (outcome in names(crd_list)) {
    # S4 (inpatient-only) is descriptive: crude only, no weighted estimate
    for (wt in if (outcome == "cdiff_inpatient") "crude" else c("crude", "iptw")) {
      d <- crd_list[[outcome]]
      if (wt == "crude") d$w <- 1
      sf <- aj_survfit_at(aj_survfit(d))
      diffs <- unlist(lapply(c("PPI", "H2RA"), function(a) {
        k <- d$treatment == a
        hand <- aj_cuminc(d$time[k], d$status[k], d$w[k])
        s <- sf[sf$treatment == a, ]
        c(hand$cif_event - s$cif_event, hand$cif_death - s$cif_death)
      }))
      rows[[length(rows) + 1]] <- data.frame(
        check = sprintf("aj_hand_vs_survfit_%s_%s", outcome, wt),
        max_abs_diff = max(abs(diffs)), passed = max(abs(diffs)) < tol)
    }
  }
  res <- do.call(rbind, rows)
  if (!all(res$passed)) stop("ITT checks failed: ", paste(res$check[!res$passed], collapse = ", "))
  res
}

#' Weighted cumulative incidence curves (C. diff and death) by arm, from survfit
#'
#' @return Data frame: treatment, time, state (C. diff / Death), cif.
itt_curves <- function(crd) {
  fit <- aj_survfit(crd)
  s <- summary(fit, times = 0:study_dates()$followup, extend = TRUE)
  arm <- sub("^treatment=", "", as.character(s$strata))
  rbind(data.frame(treatment = arm, time = s$time, state = "C. difficile infection",
                   cif = s$pstate[, which(s$states == "event")]),
        data.frame(treatment = arm, time = s$time, state = "Death (competing event)",
                   cif = s$pstate[, which(s$states == "death")]))
}

#' Plot weighted cumulative incidence curves, one panel per state
plot_itt_cuminc <- function(curves, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  p <- ggplot2::ggplot(curves, ggplot2::aes(x = .data$time, y = 100 * .data$cif,
                                            colour = .data$treatment)) +
    ggplot2::geom_step(linewidth = 0.8) +
    ggplot2::facet_wrap(~state, nrow = 1) +
    ggplot2::scale_colour_manual(values = c(PPI = "#1b6ca8", H2RA = "#d1821e"), name = NULL) +
    ggplot2::scale_x_continuous(breaks = c(0, 90, 180, 270, 365)) +
    ggplot2::labs(x = "Days since treatment start", y = "Cumulative incidence (%)",
                  title = "IPTW-weighted cumulative incidence (Aalen-Johansen), ITT analog",
                  caption = "DE-SynPUF synthetic data: no clinical conclusion can be drawn.") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "top")
  ggplot2::ggsave(path, p, width = 9, height = 4.5, dpi = 150, bg = "white")
  path
}

#' S4: inpatient-only C. diff, descriptive only (counts and crude risk by arm)
s4_descriptive <- function(crd) {
  do.call(rbind, lapply(c("PPI", "H2RA"), function(a) {
    k <- crd$treatment == a
    aj <- aj_cuminc(crd$time[k], crd$status[k])
    data.frame(outcome = "cdiff_inpatient (S4, descriptive)", treatment = a, n = sum(k),
               events = sum(crd$status[k] == "event"), crude_risk_365 = aj$cif_event)
  }))
}
