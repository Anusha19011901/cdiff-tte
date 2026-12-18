# Propensity-score overlap (positivity check), protocol Section 4.1.

#' Share of each arm outside the other arm's PS range, plus PS percentiles
#'
#' @param ps_df Data frame with treatment (PPI/H2RA) and ps.
#' @return Data frame, one row per arm (aggregate only).
overlap_summary <- function(ps_df) {
  arms <- c("PPI", "H2RA")
  do.call(rbind, lapply(arms, function(a) {
    own <- ps_df$ps[ps_df$treatment == a]
    other <- ps_df$ps[ps_df$treatment != a]
    below <- own < min(other)
    above <- own > max(other)
    q <- stats::quantile(own, c(0, 0.01, 0.5, 0.99, 1), names = FALSE)
    data.frame(arm = a, n = length(own),
               other_arm_ps_min = min(other), other_arm_ps_max = max(other),
               n_below_other_range = sum(below), n_above_other_range = sum(above),
               pct_outside_other_range = 100 * mean(below | above),
               ps_min = q[1], ps_p01 = q[2], ps_median = q[3], ps_p99 = q[4], ps_max = q[5])
  }))
}

#' Plot PS densities by arm and save a PNG
#'
#' @return The file path.
plot_ps_overlap <- function(ps_df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  p <- ggplot2::ggplot(ps_df, ggplot2::aes(x = .data$ps, fill = .data$treatment)) +
    ggplot2::geom_density(alpha = 0.45, colour = NA, bounds = c(0, 1)) +
    ggplot2::scale_fill_manual(values = c(PPI = "#1b6ca8", H2RA = "#d1821e"), name = NULL) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Propensity score: P(PPI | baseline covariates)", y = "Density",
                  title = "Propensity-score overlap, PPI vs H2RA initiators") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "top")
  ggplot2::ggsave(path, p, width = 7, height = 4.5, dpi = 150, bg = "white")
  path
}
