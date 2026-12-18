library(targets)

tar_option_set(
  packages = c("DBI", "dbplyr", "dplyr", "duckdb", "lubridate", "tidyr")
)

tar_source("R")

list(
  tar_target(pipeline_check, hello_pipeline()),

  # Raw CSVs: tracked as files so a re-download triggers a reload.
  tar_target(raw_files, synpuf_raw_paths("data/raw"), format = "file"),
  tar_target(synpuf_db, {
    raw_files
    load_raw("data/raw", "data/synpuf.duckdb")
  }, format = "file"),

  # Code lists (built by scripts/build_codelists.R, committed in inst/codelists/).
  tar_target(codelist_files, list.files("inst/codelists", pattern = "\\.csv$", full.names = TRUE),
             format = "file"),

  # J1: RxNorm status of a random sample of PDE rows (network; cached by targets).
  tar_target(ndc_sample, ndc_sample_status(synpuf_db, n_rows = 2000, seed = 2026)),

  # Protocol Section 4.0 feasibility counts (aggregate only).
  tar_target(feasibility, {
    codelist_files
    feasibility_counts(synpuf_db, "inst/codelists", ndc_sample)
  }),
  tar_target(feasibility_csv, write_feasibility(feasibility, "outputs/feasibility_counts.csv"),
             format = "file"),

  # ---- Analytic cohort (protocol v1.0) --------------------------------------
  # Person-level targets stay in the _targets/ store (git-ignored); only
  # aggregate tables are written to outputs/.
  tar_target(candidates, {
    codelist_files
    cohort_candidates(synpuf_db, "inst/codelists")
  }),
  tar_target(cohort_flow_csv, write_output_csv(cohort_flow_table(candidates), "outputs/cohort_flow.csv"),
             format = "file"),
  tar_target(eligible, select_eligible(candidates)),
  tar_target(covariates, {
    codelist_files
    covariates_db(synpuf_db, "inst/codelists", eligible)
  }),
  tar_target(followup, {
    codelist_files
    followup_db(synpuf_db, "inst/codelists", eligible)
  }),
  tar_target(analytic_cohort, assemble_cohort(eligible, covariates, followup)),

  # Fails the pipeline if any check breaks (incl. counts frozen in protocol Section 7).
  tar_target(cohort_checks, validate_cohort(analytic_cohort, protocol_v1_counts())),
  tar_target(cohort_summary_csv, {
    cohort_checks
    write_output_csv(cohort_summary(analytic_cohort), "outputs/cohort_summary.csv")
  }, format = "file"),

  # ---- Propensity score, weights, balance (protocol Section 4.1, steps 2-5) --
  # Blinded: `baseline` holds only treatment and Section 3 covariates, and
  # every target below is built from it. No outcome column is reachable here.
  tar_target(baseline, {
    cohort_checks
    baseline_data(analytic_cohort)
  }),
  tar_target(table1, table1_by_arm(baseline)),
  tar_target(table1_files, write_table1(table1, "outputs/table1.csv", "outputs/table1.html"),
             format = "file"),
  tar_target(ps_fit, fit_ps(baseline)),
  tar_target(ps_model_files,
             write_ps_model(ps_fit, "outputs/ps_model_coefficients.csv",
                            "outputs/ps_model_fit.csv", "outputs/ps_model_knots.csv"),
             format = "file"),
  tar_target(ps_overlap, overlap_summary(ps_fit$ps)),
  tar_target(ps_overlap_csv, write_output_csv(ps_overlap, "outputs/ps_overlap.csv"), format = "file"),
  tar_target(ps_overlap_png, plot_ps_overlap(ps_fit$ps, "outputs/figures/ps_overlap.png"),
             format = "file"),
  tar_target(iptw, cohort_weights(ps_fit)),
  tar_target(iptw_vs_weightit, check_weights_weightit(baseline, ps_fit, iptw)),
  tar_target(weights_summary_csv, write_output_csv(weight_summary(iptw), "outputs/iptw_summary.csv"),
             format = "file"),
  tar_target(table1_weighted, table1_by_arm(baseline, iptw$w)),
  tar_target(table1_weighted_files,
             write_table1(table1_weighted, "outputs/table1_weighted.csv", "outputs/table1_weighted.html"),
             format = "file"),
  tar_target(balance, balance_table(baseline, iptw)),
  tar_target(balance_csv, write_output_csv(balance, "outputs/balance.csv"), format = "file"),
  tar_target(love_plot_png, plot_love(baseline, iptw, "outputs/figures/love_plot.png"),
             format = "file"),
  # Fails the pipeline if any |weighted SMD| >= 0.1; outcome steps will depend on it.
  tar_target(balance_gate, check_balance(balance)),

  # ---- ITT outcome analysis (protocol Section 4.1, steps 6, 7, 9) ------------
  # Unblinded only through itt_outcome_data(), which requires balance_gate.
  tar_target(itt_data, itt_outcome_data(analytic_cohort, iptw, balance_gate)),
  # cdiff (primary) and cataract (negative control); S4 is descriptive only.
  tar_target(itt_effect_data, itt_data[c("cdiff", "cataract")]),
  tar_target(itt_checks, check_itt(analytic_cohort, itt_data)),
  tar_target(itt_bootstrap, bootstrap_itt(baseline, itt_effect_data, B = 500, seed = 2026,
                                          workers = max(1, parallel::detectCores() - 1))),
  tar_target(itt_results, {
    itt_checks
    itt_results_table(itt_effect_data, itt_bootstrap)
  }),
  tar_target(itt_counts, itt_event_counts(itt_data)),
  tar_target(s4_results, s4_descriptive(itt_data$cdiff_inpatient)),
  tar_target(itt_results_csv,
             write_itt_results(itt_results, itt_counts, s4_results, itt_bootstrap,
                               "outputs/itt_results.csv"),
             format = "file"),
  tar_target(itt_cuminc_png, plot_itt_cuminc(itt_curves(itt_data$cdiff), "outputs/figures/itt_cuminc.png"),
             format = "file")
)
