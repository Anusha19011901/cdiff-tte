# Protocol: PPI vs H2RA initiation and 365-day risk of *C. difficile* infection

**Version 1.0, FROZEN 2026-12-18** (git tag `protocol-v1`). Frozen after the
feasibility counts (Section 7) and before any effect estimate was computed. From
now on, every change is recorded in the deviations log (Section 8). **[J#]** tags
point to the operational definitions in Section 2.1 and to the matching entries in
`protocol/decisions.md`.

**Data:** CMS DE-SynPUF Sample 1 (2008–2010), rebuilt by `scripts/download_synpuf.sh`.
**Codebook:** `data/raw/docs/synpuf_codebook.pdf`. Codebook section IDs (e.g. BEN-12,
IP-21-30) are cited for every data rule.

> **Interpretation caveat.** DE-SynPUF is fully synthetic. CMS states that
> relationships between variables were deliberately altered and that "analytic
> inferences to the Medicare population should not be made" (codebook, Introduction).
> This project demonstrates a target trial emulation workflow. Its estimates are
> not evidence about PPIs.

---

## 1. Question

Among Medicare beneficiaries starting acid suppression, does starting a proton
pump inhibitor (PPI), compared with starting a histamine-2 receptor antagonist
(H2RA), change the 365-day risk of *Clostridioides difficile* infection?

---

## 2. Target trial and its emulation

| Component | Ideal (target) trial | DE-SynPUF emulation |
|---|---|---|
| **Eligibility** | Adults 65+ with an indication for acid suppression; no PPI/H2RA use in the past year; no *C. diff* in the past year; alive; continuously enrolled in Medicare A, B and D. | Assessed **at index**: (a) age ≥ 65 at index from `BENE_BIRTH_DT` (BEN-2) **[J5]**; (b) 12 months of Part A, Part B and Part D coverage in the **calendar year before index**: `BENE_HI_CVRAGE_TOT_MONS` = 12 (BEN-9), `BENE_SMI_CVRAGE_TOT_MONS` = 12 (BEN-10), `PLAN_CVRG_MOS_NUM` = 12 (BEN-12). This is an **approximation**: coverage is given only as months per calendar year, so we cannot check the exact 365 days before index **[J2]**. Also 0 months of HMO coverage in that year, `BENE_HMO_CVRAGE_TOT_MONS` = 0 (BEN-11) **[J3]**; (c) no PPI or H2RA fill (`SRVC_DT`, `PROD_SRVC_ID`; PDE-3, PDE-4) in the 365 days before index **[J1]**; (d) no fills of both classes on the index date; (e) no ICD-9 00845 in any diagnosis field (see Outcome) in the 365 days before index, or on the index date **[J9, J10, J11]**; (f) alive at index: `BENE_DEATH_DT` (BEN-3) missing or after index **[J6]**; (g) a consistent coverage record: computed end of coverage after index **[J4, J19]**; (h) no oral vancomycin fill (PDE-3, PDE-4) in the 365 days before index (probable prior *C. diff*) **[J18]**. |
| **Treatment strategies** | (1) Start a PPI and stay on it for 365 days; (2) start an H2RA and stay on it for 365 days. | Same two strategies. Class membership is assigned from `PROD_SRVC_ID` (NDC11; PDE-4) using an NDC-to-ingredient codelist in `inst/codelists/` **[J1]**. |
| **Assignment** | Randomized at baseline. | Treatment class of the index fill. Exchangeability is approximated by adjusting for baseline covariates (Section 3) with IPTW. |
| **Time zero** | Randomization. Eligibility, assignment and start of follow-up all coincide. | **Index date** = date (`SRVC_DT`, PDE-3) of the first PPI or H2RA fill in 2009–2010. One index per person **[J12]**. 2008 is look-back only. Eligibility, assignment and follow-up start are all anchored to this date, which avoids immortal time. |
| **Follow-up** | From randomization to outcome, death, loss to follow-up, or 365 days. | From **index + 1 day** until the earliest of: *C. diff*, death (BEN-3), loss of coverage or start of HMO enrollment **[J4, J19]**, 31 Dec 2010 (end of data) **[J14]**, or day 365. |
| **Outcome** | Laboratory-confirmed *C. difficile* infection. | ICD-9 **00845** in any diagnosis field: inpatient `ICD9_DGNS_CD_1`–`_10` (IP-21-30) and `ADMTNG_ICD9_DGNS_CD` (IP-13); outpatient `ICD9_DGNS_CD_1`–`_10` (OP-13-22) and `ADMTNG_ICD9_DGNS_CD` (OP-31); carrier `ICD9_DGNS_CD_1`–`_8` (CAR-5-12) and `LINE_ICD9_DGNS_CD_1`–`_13` (CAR-130-142) **[J10, J11]**. Event date = `CLM_FROM_DT` (IP-4, OP-4, CAR-3) **[J9]**. **The primary outcome is confirmed only after the feasibility counts. Fallback:** if there are fewer than 50 *C. diff* events in the eligible cohort, the primary outcome becomes pneumonia hospitalization **[J17]**. |
| **Causal contrasts** | Intention-to-treat effect and per-protocol effect. | **ITT analog** (initiator, "as started"): IPTW. **Per-protocol:** artificially censor at stopping or switching **[J15]**, weighted by IPTW × IPCW **[J16]**. |
| **Competing events** | Death competes with *C. diff*. | Death (BEN-3) is a competing event, not censoring. Risks are cumulative incidences in the presence of death (total effect, which includes effects mediated through death). |
| **Analysis plan** | Compare 365-day cumulative incidence between arms. | See Section 4. |

### 2.1 Operational definitions

- **[J1] Drug identification.** `PROD_SRVC_ID` (PDE-4) contains only NDC11 codes.
  PPI (omeprazole, esomeprazole, lansoprazole, dexlansoprazole, pantoprazole,
  rabeprazole) and H2RA (famotidine, ranitidine, cimetidine, nizatidine) NDCs are
  mapped to ingredients from RxNorm (NLM RxNav API, historical NDCs included). The
  lists in `inst/codelists/` hold code, group, ingredient and RxCUI; the source,
  query steps and access date are recorded in `scripts/build_codelists.R`.
  Feasibility reports the share of PDE rows whose NDC maps to any ingredient and
  the share that maps to a PPI or H2RA. If under ~50% of PDE rows map to any
  ingredient, this is flagged before any further work.
- **[J2] Baseline coverage.** Taken from the calendar year before the index year
  (2008 file for 2009 index dates, 2009 file for 2010). Index-year counts are not
  used for eligibility, because they include months after index.
- **[J3] HMO.** `BENE_HMO_CVRAGE_TOT_MONS` (BEN-11) = 0 in the year before index.
  HMO (Medicare Advantage) care is largely missing from fee-for-service claims, so
  diagnoses and outcomes would be under-captured.
- **[J4] Loss of coverage during follow-up.** For each calendar year of follow-up,
  let *m* = the smallest of `BENE_HI_CVRAGE_TOT_MONS`, `BENE_SMI_CVRAGE_TOT_MONS`
  and `PLAN_CVRG_MOS_NUM` (BEN-9, BEN-10, BEN-12). If *m* < 12 and the person did
  not die that year, assume coverage ran without gaps from January and censor at
  the end of month *m*. A short count in the year of death reflects the death and
  does not trigger censoring. If the computed end of coverage falls on or before
  the index date, the person is excluded as an inconsistent record and counted in
  the cohort flow. Feasibility reports how many cohort members this rule affects.
- **[J5] Age.** Whole years at index, computed from `BENE_BIRTH_DT` (BEN-2) in the
  2008 beneficiary file. Feasibility counts people whose birth date differs across
  yearly files.
- **[J6] Death.** Death date = the earliest non-missing `BENE_DEATH_DT` (BEN-3)
  across the three yearly files. Death on or before index excludes the person.
  Feasibility counts claims (inpatient, outpatient, carrier, PDE) dated after death.
- **[J7] Chronic-condition flags.** Taken from the beneficiary file for the calendar
  year before index. Flags are computed from a full calendar year of claims
  (codebook Appendix 1), so index-year flags would use post-index information.
- **[J8] Utilization counts.** Inpatient stays = distinct `CLM_ID` (IP-2), because one
  claim can span up to two `SEGMENT` rows (IP-3). Outpatient visits = distinct
  `CLM_FROM_DT` (OP-4) dates.
- **[J9] Event dating.** Event date = `CLM_FROM_DT`. A *C. diff* code on the index date
  excludes the person (the infection may have prompted the prescription or already
  been underway). A claim that starts before index counts toward the look-back,
  even if it ends after index.
- **[J10] Diagnosis fields.** All diagnosis fields listed under Outcome, including
  admitting and carrier line diagnoses. The same field set applies to every
  diagnosis-based rule (baseline exclusions, GI bleed/ulcer, negative control).
- **[J11] Code format.** ICD-9 codes are matched without decimal points: exact match
  for `00845`, prefix match for ranges (e.g. `480`–`486`, `366`, `531`–`534`, `578`).
  Feasibility checks the stored format with aggregate counts only.
- **[J12] Index selection.** The first PPI or H2RA fill in 2009–2010. If that fill
  fails any eligibility criterion, the person is excluded and later fills are not
  considered.
- **[J13] Covariate codelists.**
  *Antibiotics* (systemic, oral or injectable dispensed through Part D), by ingredient:
  penicillins (amoxicillin, amoxicillin/clavulanate, ampicillin, penicillin V,
  dicloxacillin); cephalosporins (cephalexin, cefadroxil, cefaclor, cefprozil,
  cefuroxime, cefdinir, cefpodoxime, cefixime, cefditoren, ceftriaxone);
  fluoroquinolones (ciprofloxacin, levofloxacin, moxifloxacin, ofloxacin,
  norfloxacin, gemifloxacin); macrolides (azithromycin, clarithromycin,
  erythromycin); lincosamides (clindamycin); sulfonamides/trimethoprim
  (sulfamethoxazole/trimethoprim, trimethoprim); tetracyclines (doxycycline,
  minocycline, tetracycline); others (nitrofurantoin, metronidazole, linezolid).
  Class membership follows WHO ATC group J01 (antibacterials for systemic use),
  plus metronidazole (P01AB01). NDCs are mapped to ingredients from the same
  source as J1. Oral vancomycin is not a covariate here: it is an exclusion
  criterion (J18).
  *GI bleed or ulcer:* ICD-9 531–534 (gastric, duodenal, peptic and
  gastrojejunal ulcer) and 578 (gastrointestinal hemorrhage).
  *Distinct drugs:* distinct mapped ingredients. NDCs that don't map are counted
  as distinct NDCs.
- **[J14] Administrative end of data.** People with 2010 index dates are kept.
  31 Dec 2010 is treated as censoring that is unrelated to the outcome, because
  it depends only on calendar time. Sensitivity analysis S6 restricts to 2009
  index dates.
- **[J15] Treatment episodes (per-protocol).** `DAYS_SUPLY_NUM` (PDE-6) of 0 or
  missing is replaced by the median for that drug class; values above 90 are capped
  at 90. An early refill shifts the new supply to start when the previous one runs
  out, with at most 30 days carried over. **Stopping** = no new fill of the
  initiated class within the 30-day grace period after the end of supply.
  **Switching** = any fill of the other class, including adding it to the
  initiated class.
- **[J16] Censoring model.** Pooled logistic regression on 30-day person-intervals
  for remaining uncensored, with baseline covariates (Section 3) and two
  time-varying covariates measured in the **previous** interval: any inpatient stay
  and any antibiotic fill (J13 list).
- **[J17] Fallback outcome.** Pneumonia hospitalization = an inpatient claim with
  ICD-9 480–486 as the principal diagnosis (`ICD9_DGNS_CD_1`, IP-21-30). This captures
  pneumonia that caused the admission, not pneumonia acquired during a stay for
  another reason.
- **[J18] Prior oral vancomycin.** Any fill of an oral vancomycin product (NDC
  codelist in `inst/codelists/`) in the 365 days before index excludes the person.
  Oral vancomycin is used almost only to treat *C. diff*, so a fill suggests an
  infection that was never coded. Fidaxomicin was not approved until 2011, so it
  cannot appear in 2008–2010 data and is not part of this rule.
- **[J19] HMO enrollment during follow-up.** For each calendar year of follow-up
  with `BENE_HMO_CVRAGE_TOT_MONS` (BEN-11) = *h* > 0, assume the fee-for-service
  months come first and censor at the end of month 12 − *h*. When both J4 and J19
  apply, the earlier censoring date is used. As in J4, if the computed date falls
  on or before index, the person is excluded as an inconsistent record and
  counted in the cohort flow.
- **[J20] Ambiguous drug codes.** An NDC that RxNorm links to unrelated products
  in two drug groups (a reused code, e.g. famotidine at one time and ampicillin
  at another) is dropped from every list. An NDC in two groups through the same
  product (e.g. an H. pylori pack) is kept in both. Four NDCs were dropped.
- **[J21] Missing yearly beneficiary record.** If a person alive in a follow-up
  year has no beneficiary record for that year, coverage ends on 31 December of
  the previous year (handled with J4 and J19).
- **[J22] Claims without a start date.** Claims with a missing `CLM_FROM_DT`
  (IP-4, OP-4, CAR-3) are ignored by every date-based rule, and their number is
  reported in the feasibility counts.
- **[J23] Combination products at index.** An index fill of a PPI combination
  product, including H. pylori packs (PPI plus antibiotics), counts as PPI
  initiation.

---

## 3. Baseline covariates

All covariates are measured in the **365-day look-back ending the day before index**
(index − 365 to index − 1). Nothing on or after the index date is used.

| Covariate | Source (codebook) | Definition |
|---|---|---|
| Age at index | `BENE_BIRTH_DT` (BEN-2) | Whole years at index **[J5]**. Modeled with splines. |
| Sex | `BENE_SEX_IDENT_CD` (BEN-4) | 1 = male, 2 = female. |
| Race | `BENE_RACE_CD` (BEN-5) | 1 White, 2 Black, 3 Others, 5 Hispanic (there is no code 4). |
| 11 chronic condition flags | `SP_ALZHDMTA`, `SP_CHF`, `SP_CHRNKIDN`, `SP_CNCR`, `SP_COPD`, `SP_DEPRESSN`, `SP_DIABETES`, `SP_ISCHMCHT`, `SP_OSTEOPRS`, `SP_RA_OA`, `SP_STRKETIA` (BEN-13 to BEN-23) | 1 = yes, 2 = no. Taken from the beneficiary file for the **calendar year before index** **[J7]**. |
| Inpatient stays | Inpatient claims (IP-2 `CLM_ID`, IP-4) | Count of distinct `CLM_ID` with `CLM_FROM_DT` in the look-back **[J8]**. |
| Outpatient visits | Outpatient claims (OP-4) | Count of distinct `CLM_FROM_DT` dates in the look-back **[J8]**. |
| Distinct drugs | PDE (PDE-4) | Count of distinct ingredients filled in the look-back **[J13]**. |
| Prior antibiotic fills | PDE (PDE-3, PDE-4) | Any fill of an antibiotic on the J13 list in the look-back **[J13]**. |
| Prior GI bleed or ulcer | IP-21-30, IP-13, OP-13-22, OP-31, CAR-5-12, CAR-130-142 | Any claim with ICD-9 531–534 or 578 in the look-back **[J10, J13]**. |
| Index year | Index date | 2009 or 2010. |

---

## 4. Analysis plan

### 4.0 Feasibility checks (before freezing `protocol-v1`)

Aggregate counts only:
- share of PDE rows whose NDC maps to any ingredient, and the share that maps to
  a PPI or H2RA (stop and flag if under ~50% map) **[J1]**;
- stored ICD-9 code format **[J11]**;
- people whose birth date differs across yearly files **[J5]**;
- claims dated after death **[J6]**;
- cohort members affected by the coverage-loss rule and by the HMO rule, and
  people excluded as inconsistent records **[J4, J19]**;
- people excluded for a prior oral vancomycin fill **[J18]**;
- cohort size by arm, and *C. diff* events by arm (the decision rule for the
  primary outcome, see Section 2) **[J17]**.

### 4.1 Main analysis

1. **Cohort flow:** report counts excluded at each eligibility step, by arm,
   including inconsistent coverage records **[J4, J19]**.
2. **Table 1:** baseline covariates by arm, unweighted and weighted, with
   standardized mean differences (SMD).
3. **Propensity score:** logistic regression of PPI (vs H2RA) on all Section 3
   covariates, with natural cubic splines for age and the count variables.
4. **Weights:** stabilized IPTW, i.e. P(A = a) / P(A = a | L).
5. **Balance:** target |SMD| < 0.1 for every covariate after weighting. If not
   met, revise the PS model (interactions, more spline knots) before looking at
   outcomes. The outcome is not examined until balance is accepted.
6. **Outcome estimation:** weighted cumulative incidence of the outcome, treating
   death as a competing event (weighted Aalen–Johansen), by arm.
7. **Effect measures:** 365-day risk difference and risk ratio (PPI vs H2RA).
8. **Per-protocol:** artificial censoring at stopping or switching **[J15]**, with
   IPCW from the censoring model **[J16]**. Final weight = IPTW × IPCW.
9. **Uncertainty:** 95% CIs from 500 nonparametric bootstrap samples of
   individuals. The full procedure (PS model, weights, IPCW, estimation) is
   refitted in each sample.
10. **Implementation:** estimators are written by hand first, then checked
    against `WeightIt` (IPTW) and `TrialEmulation`/`ccwr` (per-protocol).

---

## 5. Pre-specified sensitivity analyses

| # | Analysis | What it probes |
|---|---|---|
| S1 | Truncate weights at the 1st/99th percentiles | Influence of extreme weights / near-positivity violations |
| S2 | Per-protocol grace period of 15 days and of 60 days (primary: 30) | Sensitivity of the stopping definition |
| S3 | 180-day washout for prior PPI/H2RA use (primary: 365) | New-user definition |
| S4 | Inpatient-only outcome (inpatient claims only). **Descriptive only:** report event counts and crude cumulative incidence by arm, with no effect estimate. Decided 2026-12-18 from the feasibility event count (17 events: 10 PPI, 7 H2RA), before any effect estimate was computed. | Outcome misclassification from outpatient/carrier codes |
| S5 | E-value for the primary risk ratio and its CI bound | Strength of unmeasured confounding needed to explain the result away |
| S6 | Restrict to 2009 index dates **[J14]** | Everyone can be followed for the full 365 days, so no reliance on the administrative-censoring assumption |
| NC | Negative control outcome: cataract (ICD-9 366.x), same pipeline | Residual confounding. No causal effect is expected, so a non-null result signals bias. |

---

## 6. Limitations and extensions

**Limitations**
- **Synthetic data.** Relationships between variables were deliberately altered,
  so estimates carry no information about real PPI effects (see caveat above).
- **OTC acid suppression is not captured.** Over-the-counter H2RAs and PPIs
  never appear in Part D claims. Some "new users" may already be using them,
  probably more often in the H2RA arm.
- **Coverage is approximated from yearly month counts** (J2, J4). Exact
  enrollment dates are not available.
- **Chronic-condition flags are 12–24 months old at index** (J7), because only
  the previous calendar year's flags are free of post-index information.
- **No laboratory results, smoking or BMI.** These are potential unmeasured
  confounders. The E-value (S5) and negative control (NC) partly address this.
- **Drugs given in hospital are not in Part D.** Antibiotic exposure, both at
  baseline and in the censoring model, is therefore undercounted.
- **A prior metronidazole fill is ambiguous.** In 2009–2010 metronidazole was
  first-line *C. diff* treatment, and it is also used against *H. pylori*. A
  prior fill may therefore reflect an uncoded past infection, not just ordinary
  antibiotic exposure. It is kept in the antibiotic covariate.
- **Distinct-drug count slightly overcounts.** Only drugs on the project code
  lists are mapped to ingredients; other drugs are counted by NDC, so two NDCs
  for the same unlisted ingredient count twice (decision C5).

**Extensions**
- **Sequential trials from every eligible fill** (J12): emulate a new trial at
  each eligible fill rather than only the first. This uses more of the data, but
  people then appear in several trials, so variance estimation must account for
  that (cluster-robust or bootstrap by person).

---

## 7. Feasibility results (2026-12-18)

From `outputs/feasibility_counts.csv` (aggregate counts only), produced by the
`feasibility` target in `_targets.R`. No effect estimates were computed.

**Drug identification (J1).** In a random sample of 2,000 PDE rows, 100% of NDCs
map to an RxNorm drug (95% CI 99.8–100%), so the < 50% stop rule is not triggered.
PPI fills are 2.1% of PDE rows, H2RA 0.9%, antibiotics 3.6%.

**Data checks.** ICD-9 codes are stored without decimal points (J11). Birth and
death dates agree across yearly files, and no claims are dated after death
(J5, J6). Claims without a start date: 68 inpatient, 11,253 outpatient, 0 carrier
(J22).

**Cohort flow** (people remaining after each step):

| Step | All | PPI | H2RA |
|---|---:|---:|---:|
| 1. First PPI or H2RA fill in 2009–2010 | 45,394 | 32,256 | 13,102 |
| 2. Not both classes on the index date (36 removed) | 45,358 | 32,256 | 13,102 |
| 3. Age 65+ | 36,911 | 26,315 | 10,596 |
| 4. 12 months of Part A, B and D in the year before index | 32,036 | 22,855 | 9,181 |
| 5. 0 HMO months in the year before index | 20,516 | 14,650 | 5,866 |
| 6. No PPI or H2RA fill in the 365 days before index | 12,619 | 8,917 | 3,702 |
| 7. No *C. diff* code in the 365 days before or on index | 12,356 | 8,731 | 3,625 |
| 8. No oral vancomycin fill in the 365 days before index | 12,339 | 8,719 | 3,620 |
| 9. Alive at index | 12,339 | 8,719 | 3,620 |
| 10. Consistent coverage record (J4, J19; 751 removed) | **11,588** | **8,194** | **3,394** |

**Events during follow-up** (median follow-up 365 days in both arms):

| Outcome | All | PPI | H2RA |
|---|---:|---:|---:|
| ***C. diff*, any diagnosis field (primary)** | **139** | **92** | **47** |
| *C. diff*, inpatient claims only (S4, descriptive) | 17 | 10 | 7 |
| *C. diff*, 2009 index dates only (S6) | 113 | 78 | 35 |
| Pneumonia hospitalization (J17 fallback) | 74 | 56 | 18 |
| Cataract (negative control) | 2,447 | 1,780 | 667 |
| Death (competing event) | 155 | 106 | 49 |
| Censored for coverage loss or HMO (J4, J19) | 1,009 | 736 | 273 |

**Decision on the primary outcome (J17).** There are 139 *C. diff* events, which
meets the ≥ 50 threshold, so *C. diff* stays the primary outcome and the pneumonia
fallback is not used. The H2RA arm has 47 events, so its estimates will be
imprecise.

---

## 8. Deviations log

Changes made after the protocol was frozen as `protocol-v1` (2026-12-18).

| Date | Change | Reason |
|---|---|---|
| 2026-12-18 | Added C5 limitation (distinct-drug overcount). | Disclosure only; no change to methods. |
