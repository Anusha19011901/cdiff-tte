# Decisions log

## Data provenance

**2026-12-08.** We use CMS DE-SynPUF **Sample 1**, and only Sample 1. The 20
samples are disjoint sets of synthetic beneficiaries, so one sample is a
self-contained cohort. Files, stored locally in `data/raw/` and never committed:

- `DE1_0_2008_Beneficiary_Summary_File_Sample_1.csv`
- `DE1_0_2009_Beneficiary_Summary_File_Sample_1.csv`
- `DE1_0_2010_Beneficiary_Summary_File_Sample_1.csv`
- `DE1_0_2008_to_2010_Inpatient_Claims_Sample_1.csv`
- `DE1_0_2008_to_2010_Outpatient_Claims_Sample_1.csv`
- `DE1_0_2008_to_2010_Carrier_Claims_Sample_1A.csv`
- `DE1_0_2008_to_2010_Carrier_Claims_Sample_1B.csv`
- `DE1_0_2008_to_2010_Prescription_Drug_Events_Sample_1.csv`

On the CMS site, the download link for the 2010 beneficiary summary file is
mislabeled `sample_20` (`de1_0_2010_beneficiary_summary_file_sample_20.zip`),
but the zip contains the Sample 1 CSV. Check: all 112,754 distinct
`DESYNPUF_ID`s in the 2010 file (100%) also appear in the 2008 file
(116,352 IDs) and in the 2009 file (114,538 IDs). A file from a different
sample would share no IDs, so this confirms the 2010 file is Sample 1.

Correction to the wording above: CMS hosts **two different files** with the
same name, `de1_0_2010_beneficiary_summary_file_sample_20.zip`:

- `.../statistics-trends-and-reports/synpufs/downloads/...` is the link on the
  CMS Sample 1 page. It contains `DE1_0_2010_Beneficiary_Summary_File_Sample_1.csv`,
  and its zip is byte-identical to the one used here.
- `.../downloadable-public-use-files/synpufs/downloads/...`, the folder where
  the other Sample 1 zips live, is the real Sample 20. It contains
  `..._Sample_20.csv`, which has a different checksum.

Guessing the URL from the other files' pattern gives the wrong sample.
`scripts/download_synpuf.sh` uses the correct path and checks every CSV's
SHA-256. A run from scratch on 2026-12-08 reproduced all 8 CSVs exactly.

CMS documentation (data users document, codebook, FAQ) is saved in
`data/raw/docs/`.

## Protocol judgment calls (protocol v0.2)

Full rules are in `protocol/protocol.md`, Section 2.1, under the same J numbers.

**2026-12-18**

- **J1 Drug identification:** map NDC11 (`PROD_SRVC_ID`) to ingredients from a public source; report the share of PDE rows that map to any ingredient and to PPI/H2RA, and flag if under ~50% map. *Reason:* the PDE file has no drug names, and its NDCs were synthesized, so coverage of the mapping must be shown before it is trusted.
- **J2 Baseline coverage:** require 12 months of Part A, B and D in the calendar year before index. *Reason:* the index-year counts include months after index, which would select on the future.
- **J3 HMO exclusion:** require 0 HMO months in the year before index. *Reason:* Medicare Advantage care is mostly missing from fee-for-service claims, so covariates and outcomes would be under-captured.
- **J4 Loss of coverage:** censor at the end of month *m* (the smallest of the A/B/D counts) in any non-death year with *m* < 12; exclude people whose computed coverage ends on or before index as inconsistent records; report both counts in feasibility. *Reason:* yearly counts are the only coverage data, "gap-free from January" is the simplest defensible assumption, and an end date before index means the record contradicts itself.
- **J5 Age:** whole years at index from the 2008 `BENE_BIRTH_DT`. *Reason:* birth dates are coarsened and may differ across years, so one fixed source is used.
- **J6 Death:** earliest non-missing `BENE_DEATH_DT` across years; also count claims dated after death in feasibility. *Reason:* one consistent death date is needed for the competing event, and claims after death would show how reliable it is.
- **J7 Chronic-condition flags:** use the calendar year before index. *Reason:* the flags summarize a whole calendar year, so index-year flags would include post-index claims.
- **J8 Utilization counts:** inpatient stays = distinct `CLM_ID`, outpatient visits = distinct `CLM_FROM_DT` dates. *Reason:* one inpatient claim can span two segment rows, and one visit can generate several claims.
- **J9 Event dating:** event date = `CLM_FROM_DT`; a *C. diff* code on the index date excludes the person. *Reason:* the start date is the earliest evidence of the event, and a same-day code suggests the infection came before or prompted treatment.
- **J10 Diagnosis fields:** use every diagnosis field (claim, admitting and carrier line codes) for every diagnosis rule. *Reason:* it captures the most events, and S4 (inpatient-only) checks how much this matters.
- **J11 Code format:** match ICD-9 without decimals (exact for 00845, prefix for ranges); confirm the format with aggregate counts. *Reason:* the codebook doesn't state the format, so it has to be checked.
- **J12 Index selection:** first PPI/H2RA fill in 2009–2010 only, with sequential trials listed as an extension. *Reason:* one trial per person keeps variance estimation simple; sequential trials would add data but need clustered variance.
- **J13 Covariate codelists:** antibiotics = ATC J01 ingredients in the major oral and injectable classes plus metronidazole; GI bleed/ulcer = ICD-9 531–534 and 578; distinct drugs counted as ingredients. *Reason:* antibiotics are the strongest *C. diff* risk factor, and GI bleeding or ulcers drive the choice of PPI, so both are key confounders.
- **J14 End of data:** keep 2010 index dates and censor at 31 Dec 2010; add S6 restricting to 2009 index dates. *Reason:* censoring based only on calendar time is plausibly unrelated to the outcome, and S6 checks that assumption.
- **J15 Treatment episodes:** set 0 or missing days' supply to the class median, cap days' supply at 90, carry over at most 30 days of stockpile, and count adding the other class as switching. *Reason:* the FAQ warns of zero days' supply, and the caps stop implausible values from stretching episodes.
- **J16 Censoring model:** pooled logistic on 30-day intervals, with baseline covariates plus a previous-interval inpatient stay and a previous-interval antibiotic fill. *Reason:* antibiotics and hospitalization likely predict both stopping the drug and *C. diff*, so they must be in the censoring weights.
- **J17 Fallback outcome:** pneumonia hospitalization = ICD-9 480–486 as the principal inpatient diagnosis. *Reason:* a principal diagnosis picks out pneumonia that caused the admission, not pneumonia acquired in hospital.

**2026-12-18 (second round)**

- **J13 update, antibiotic list:** keep ceftriaxone, nitrofurantoin, linezolid and metronidazole. Add a limitation that a prior metronidazole fill may reflect an uncoded past *C. diff* (it was first-line treatment in 2009–2010 and is also used for *H. pylori*). *Reason:* all four are systemic antibacterials that raise *C. diff* risk; the ambiguity is disclosed, not hidden by dropping the drug.
- **J18 Prior oral vancomycin:** exclude anyone with an oral vancomycin fill in the 365-day look-back; fidaxomicin is not included (approved 2011, so absent from 2008–2010 data). *Reason:* oral vancomycin is used almost only to treat *C. diff*, so a fill signals a probable uncoded prior infection.
- **J16 confirmed:** the inpatient-stay and antibiotic covariates in the censoring model are both lagged one interval. *Reason:* the model may only use information from before each censoring time.
- **J10 confirmed:** every diagnosis rule uses all diagnosis fields. *Reason:* one consistent field set across outcome, exclusions, covariates and negative control.
- **J19 HMO during follow-up:** treat like loss of coverage; assume fee-for-service months come first and censor at the end of month 12 − *h* (*h* = HMO months that year); use the earlier of the J4 and J19 dates; exclude as inconsistent if the date falls on or before index. *Reason:* HMO months produce no fee-for-service claims, so outcomes would go silently missing.
- **Limitation added:** drugs given in hospital aren't in Part D, so antibiotic exposure is undercounted. *Reason:* readers need to know that the antibiotic covariates and censoring model miss inpatient exposure.

**2026-12-18 (feasibility and freeze)**

- **J20 Ambiguous drug codes:** drop NDCs that RxNorm links to unrelated products in two drug groups; keep NDCs shared through the same product (e.g. H. pylori packs). Four NDCs dropped. *Reason:* a reused code can't tell us which drug was dispensed, and without this rule 4 people were wrongly flagged as starting on an H. pylori pack.
- **J21 Missing yearly record:** a person alive in a follow-up year with no beneficiary record for it has coverage end on 31 December of the previous year. *Reason:* no record means no evidence of coverage; treating it like 0 covered months matches J4. (It affected nobody in Sample 1.)
- **J22 Claims without a start date:** ignored by every date-based rule; counts reported (68 inpatient, 11,253 outpatient, 0 carrier). *Reason:* an undated claim can't be placed before or after index; reporting the counts keeps the loss visible.
- **J23 Combination products at index:** a PPI combination fill, including an H. pylori pack, counts as PPI initiation. *Reason:* the patient did start a PPI; the accompanying antibiotics are a strong confounder, which the baseline antibiotic covariate and the outcome model have to handle. (No eligible person started on a pack.)
- **Drug code lists slimmed** to code, group, ingredient, RxCUI; full provenance kept in `scripts/build_codelists.R`. *Reason:* repeated source text made the lists 11 MB; the slim lists are 2.8 MB and still traceable through RxCUI.
- **S4 descriptive only:** the inpatient-only outcome is reported as counts and crude cumulative incidence, with no effect estimate. Decided from the feasibility event count (17 events: 10 PPI, 7 H2RA), before any effect estimate was computed. *Reason:* 17 events can't support a weighted effect estimate, and deciding this before seeing results rules out choosing the analysis to fit the answer.
- **Primary outcome confirmed:** *C. diff* (139 events: 92 PPI, 47 H2RA) meets the ≥ 50 rule, so the pneumonia fallback is not used. *Reason:* the pre-specified J17 rule, applied as written.
- **Protocol frozen** as Version 1.0 (git tag `protocol-v1`). *Reason:* freezing after feasibility and before any effect estimate means later changes are visible as deviations, not quiet edits.

**2026-12-18 (analytic cohort)**

- **C1 Zero follow-up at end of data:** keep the 2 PPI initiators indexed on 2010-12-31 (0 days of follow-up), because the frozen protocol has no rule excluding them; the validation allows 0 days only for that index date and reports the count. No deviation: the cohort stays at the frozen 11,588. *Reason:* changing the frozen cohort for 2 people who add no person-time to any estimate would be a deviation with no benefit.
- **C2 Same-day ties:** *C. diff* > death > censoring; an event on the censoring date counts. *Reason:* claims are dated by day, so a person is still under follow-up on their last covered day.
- **C3 Censor-reason priority on ties:** coverage (J4, and J21 labelled "coverage") > hmo (J19) > end_of_data > day_365. *Reason:* losing coverage is the reason that most threatens outcome capture, so it is reported first.
- **C4 Sex and race:** taken from the 2008 beneficiary file. *Reason:* they are constant in DE-SynPUF and 2008 is the one year everyone has a record.
- **C5 Distinct drugs:** listed drugs counted by ingredient, unlisted drugs by NDC. *Reason:* only the project code lists carry an ingredient mapping; the slight overcount is recorded as a limitation (protocol Section 6).
- **C6 Secondary outcomes:** pneumonia, cataract and inpatient-only *C. diff* dates are the first within 365 days, counted only up to each person's censoring date. *Reason:* the same follow-up window as the primary outcome.
- **C7 Raw C. diff date:** the column is `c_diff_date_raw`, the first *C. diff* within 365 days even if after censoring; `event_type` is the source of truth for whether it counts. *Reason:* keeps the claim date for audit while the name prevents mistaking it for the counted event date.
- **C8 Audit columns:** `lookback_start`, `lookback_end`, `chronic_flags_year` and `last_covariate_date` stay in the analytic cohort. *Reason:* anyone can verify that no covariate uses the index date or later.
- **C9 H. pylori packs in the look-back:** count as prior antibiotic exposure. *Reason:* the pack contains amoxicillin and clarithromycin; consistent with J23.
- **C10 Recoding:** chronic flags 2 → 0; no claims → 0 (not missing); treatment labelled "PPI"/"H2RA" with H2RA as reference. *Reason:* DE-SynPUF codes "no" as 2, and absence of claims means no recorded use.

**2026-12-18 (propensity score, weights, balance)**

- **P1 Spline knots:** natural cubic splines for age and the three count variables, with knots at the 5th/35th/65th/95th percentiles (Harrell's 4-knot default, 3 df); for inpatient stays, where the percentiles coincide, knots at 0, 1 and 2 (2 df). Knots come from the pooled cohort. *Reason:* 3 df is flexible enough for 11,588 people without overfitting, the curve is linear beyond the outer knots so extreme values can't bend it, and the fallback still separates 0, 1 and 2 stays.
- **P2 SMD definition:** SMD = (PPI − H2RA) / pooled unweighted SD, with p(1 − p) as the variance for binary variables; checked against cobalt. *Reason:* a fixed denominator means weighting only changes the difference, so before and after are on the same scale.
- **P3 Table 1 statistics:** age as mean (SD), counts as median [IQR], binary variables as n (%); weighted versions use the sum of weights, weighted mean and SD, and weighted quantiles. *Reason:* the counts are heavily skewed, so a median describes them better than a mean.
- **P4 Model terms:** race as indicators with White as reference; index year as a 2010 indicator; counts entered as splines, not log-transformed. *Reason:* standard coding; splines handle the pile-up at 0 without an arbitrary log(x + 1).
- **P5 Blinding:** the PS stage reads only treatment and Section 3 covariates; every outcome target depends on a balance gate that fails if any |weighted SMD| ≥ 0.1. *Reason:* the outcome can't influence PS-model choices if the code can't reach it until balance is accepted.
- **P6 Overlap and trimming:** overlap = share of each arm outside the other arm's PS range; no trimming in the main analysis. *Reason:* the protocol has no trimming rule; weight truncation is sensitivity analysis S1.
- **P7 Weighted Table 1:** produced as a separate table (outputs/table1_weighted.*) with unweighted and weighted SMDs side by side. *Reason:* protocol step 2 asks for both versions.
- **P8 Outputs and packages:** PS model summary split into coefficients, fit statistics and knots files; HTML tables via knitr; added cobalt, ggplot2, knitr, splines, WeightIt and withr. *Reason:* knitr avoids a heavier table dependency; separate files keep each table tidy.

**2026-12-18 (ITT analysis)**

- **I1 Zero follow-up:** the 2 people indexed on 2010-12-31 enter the Aalen-Johansen estimator censored at time 0; they stay in the cohort and the PS model but contribute to no risk set. *Reason:* keeps the frozen cohort (C1) without letting 0 days of follow-up affect any estimate; survfit handles them the same way.
- **I2 Outcome-specific follow-up:** secondary outcomes (cataract, S4 inpatient-only C. diff) have their own follow-up, ended by that outcome, death or censoring, not by C. diff; for S4, outpatient and carrier C. diff codes are ignored. *Reason:* ending the negative control's follow-up at the primary outcome would tie the two outcomes together.
- **I3 AJ conventions:** event > death > censoring on ties (C2); people censored at day t remain in the risk set at t. *Reason:* the standard convention, and the one survfit uses, so the hand-coded and package estimates match.
- **I4 Bootstrap:** 500 resamples of people; each refits the spline knots, the PS model, the marginal P(PPI), the weights and the AJ; crude and weighted estimates use the same resamples; percentile 95% CIs; seed 2026 with furrr per-replicate L'Ecuyer streams (results do not depend on the number of workers). *Reason:* the CI must reflect uncertainty in every estimated step (protocol Section 4.1, step 9).
- **I5 Competing-event risk reported:** the 365-day risk of death is reported alongside each outcome, with bootstrap CIs. *Reason:* a cumulative incidence under competing risks can only be read next to the risk of the competing event.
- **I6 Output format:** risks as proportions and risk differences on the risk scale; outputs/itt_results.csv in long format with a section column (estimate, counts, s4_descriptive, bootstrap). *Reason:* one machine-readable file holds every number reported.
- **I7 Negative-control interpretation:** cataract (IPTW RR 1.08, 95% CI 0.99–1.16; crude RR 1.10, 1.01–1.19) is reported as "borderline: CI includes the null, slight residual confounding not excluded". Note: cataract is a detection-sensitive outcome, so more healthcare contact (more visits, more eye examinations) can raise diagnosis rates without any change in true incidence; a small excess in the arm with more contact is therefore expected even without confounding of the C. diff estimate. *Reason:* the pre-specified reading (a non-null result signals bias) needs an honest middle category when the CI just reaches 1.
- **I8 Packages:** furrr, future and survival added to DESCRIPTION and renv.lock. *Reason:* survfit for the package check of the AJ estimator; furrr/future for the parallel, reproducible bootstrap.
