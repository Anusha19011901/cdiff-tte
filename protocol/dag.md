# Causal diagram: PPI vs H2RA and *C. difficile*

This file explains why each Section 3 covariate is in the propensity-score model.
For each one it gives the reason it might affect both the choice of PPI over H2RA
and the risk of *C. diff* (a common cause, or confounder). It also flags
covariates that may not be true confounders. Every covariate is measured before
the index date: the 365-day look-back ending the day before index, the
beneficiary file for the calendar year before index (chronic flags), or fixed
traits (age, sex, race). None can be affected by the treatment.

This diagram is about the real clinical question. DE-SynPUF is synthetic, and
CMS deliberately weakened the links between variables. So the fitted model
(c-statistic 0.54) does not test these arrows. It shows only that the synthetic
data contains little confounding.

## Diagram (dagitty)

Paste into <https://www.dagitty.net/dags.html> or `dagitty::dagitty()`.

```
dag {
  A [exposure, label="PPI (vs H2RA) at index"]
  Y [outcome, label="C. diff within 365 days"]
  U [latent, label="Unmeasured: OTC acid suppression, nursing home, steroids, antiplatelets, frailty"]

  age; sex; race; index_year
  alzheimers; heart_failure; kidney; cancer; copd; depression; diabetes
  ischemic_heart; osteoporosis; ra_oa; stroke
  inpatient_stays; outpatient_visits; distinct_drugs; prior_antibiotic; prior_gi_bleed_ulcer

  A -> Y

  age -> A; age -> Y
  sex -> A; sex -> Y
  race -> A; race -> Y
  index_year -> A; index_year -> Y

  alzheimers -> A; alzheimers -> Y
  heart_failure -> A; heart_failure -> Y
  kidney -> A; kidney -> Y
  cancer -> A; cancer -> Y
  copd -> A; copd -> Y
  depression -> A; depression -> Y
  diabetes -> A; diabetes -> Y
  ischemic_heart -> A; ischemic_heart -> Y
  osteoporosis -> A; osteoporosis -> Y
  ra_oa -> A; ra_oa -> Y
  stroke -> A; stroke -> Y

  inpatient_stays -> A; inpatient_stays -> Y
  outpatient_visits -> A; outpatient_visits -> Y
  distinct_drugs -> A; distinct_drugs -> Y
  prior_antibiotic -> A; prior_antibiotic -> Y
  prior_gi_bleed_ulcer -> A; prior_gi_bleed_ulcer -> Y

  age -> { alzheimers heart_failure kidney cancer copd diabetes ischemic_heart osteoporosis ra_oa stroke }
  { heart_failure kidney cancer copd stroke alzheimers } -> inpatient_stays
  { inpatient_stays copd cancer } -> prior_antibiotic
  { ischemic_heart stroke ra_oa } -> prior_gi_bleed_ulcer
  { alzheimers heart_failure kidney cancer copd depression diabetes ischemic_heart osteoporosis ra_oa stroke } -> distinct_drugs
  outpatient_visits -> distinct_drugs

  U -> A; U -> Y
}
```

With every measured covariate a common cause of A and Y, the minimal sufficient
adjustment set is the full Section 3 list, *if* U did not exist. U is the reason
for the residual-confounding limitations, the E-value (S5) and the cataract
negative control (NC).

## Why each covariate is there

**Age.** Older patients are more often started on a PPI: these are stronger
drugs, and H2RAs need dose cuts and can cause confusion in the very old. Age is
also one of the strongest risk factors for *C. diff*: immune ageing, more
hospital contact and more antibiotics.

**Sex.** Prescribing differs slightly by sex, for example through
osteoporosis-related caution in women. *C. diff* is more common in women in
most US surveillance data.

**Race.** Race stands in for differences in access, formulary and prescriber,
which can shift the PPI/H2RA choice. Recorded *C. diff* incidence also differs
by race, partly through healthcare use and testing.

**Index year (2009 vs 2010).** Prescribing changed over calendar time: more
PPIs went generic, and FDA safety communications appeared (the
clopidogrel–omeprazole interaction in Nov 2009, PPI fracture risk in May 2010).
*C. diff* incidence and testing were also changing over time. Index year also
predicts follow-up length (2010 starters are cut off at 31 Dec 2010), so it is a
common cause of censoring too.

**Chronic conditions (prior calendar year).**
- *Alzheimer's / dementia:* signals frailty and nursing-home residence. Both
  shape prescribing (crushed or once-daily drugs, care-home formularies), and
  nursing homes are a major *C. diff* reservoir.
- *Heart failure:* adds polypharmacy, bleeding prophylaxis with
  anticoagulants or antiplatelets (favours a PPI), and frequent admissions
  (raises *C. diff* risk).
- *Chronic kidney disease:* H2RAs are cleared by the kidney and need dose
  changes, which pushes prescribers toward PPIs. CKD is an independent
  *C. diff* risk factor and brings more healthcare contact.
- *Cancer:* GI symptoms and chemotherapy-related mucositis lead to stronger
  acid suppression. Chemotherapy, neutropenia and admissions raise *C. diff*
  risk.
- *COPD:* steroid bursts (gastric protection) affect the drug choice.
  Steroids, antibiotic-treated exacerbations and admissions raise *C. diff*
  risk.
- *Depression:* related to the GI symptom burden and polypharmacy that drive
  the choice. Some antidepressants have been linked with *C. diff*.
  **Possibly a weak confounder** (see flags).
- *Diabetes:* gastroparesis and polypharmacy affect the choice. Diabetes
  raises infection risk and healthcare contact.
- *Ischemic heart disease:* aspirin or dual antiplatelet therapy is the
  classic reason for PPI gastroprotection; the 2009 clopidogrel warning pushed
  some prescribers toward H2RAs. Cardiac admissions and procedures raise
  *C. diff* risk.
- *Osteoporosis:* fracture concerns may steer prescribers away from PPIs
  (2010 FDA communication). Osteoporosis also marks frailty and steroid use,
  which raise *C. diff* risk. **Flagged** (see below).
- *Rheumatoid arthritis / osteoarthritis:* chronic NSAID use is a leading
  reason for PPI gastroprotection. RA brings immunosuppressants and steroids,
  which raise infection risk.
- *Stroke / TIA:* involves antiplatelet therapy (gastroprotection), dysphagia
  and feeding tubes (acid suppression), and rehabilitation or nursing stays
  (*C. diff* exposure).

**Inpatient stays.** Hospital stays start many PPI prescriptions (stress-ulcer
prophylaxis continued at discharge). They are also the main place where people
are exposed to *C. diff* spores and to antibiotics. This is probably the single
strongest measured confounder.

**Outpatient visit days.** More contact with the health system means more
opportunities to be prescribed a PPI, and more chances to be tested for and
diagnosed with *C. diff*. It is a marker of illness burden and of detection.

**Distinct drugs.** Polypharmacy marks overall illness and frailty, and drug
lists with NSAIDs, anticoagulants or steroids call for gastroprotection. More
drugs also tracks antibiotic exposure and comorbidity, which raise *C. diff*
risk.

**Prior antibiotic fill.** Antibiotics are the strongest modifiable *C. diff*
risk factor. They also go with infections and conditions (for example,
*H. pylori* testing and dyspepsia work-ups) that influence the acid-suppression
choice.

**Prior GI bleed or ulcer.** This is the strongest indication for choosing a
PPI over an H2RA. GI bleeds lead to admissions, transfusions and endoscopies,
which raise *C. diff* risk.

## Flags: covariates that might not be confounders

1. **Osteoporosis: may mostly affect treatment.** If its only link to
   *C. diff* runs through frailty and steroids, which are partly captured by age
   and other covariates, it behaves like an instrument (a cause of treatment
   only). Adjusting for an instrument adds no bias reduction. It inflates
   variance and can amplify bias from unmeasured confounding ("Z-bias"). It is
   kept, because steroid exposure, which raises *C. diff* risk, is unmeasured
   and osteoporosis is a proxy for it. Of all the covariates, it is the one most
   likely to be instrument-like.
2. **Depression: the link to either side is weak.** If it affects neither the
   choice nor *C. diff*, including it costs a little precision and nothing
   else. It is kept because it is pre-specified, and dropping covariates after
   seeing the data invites specification searching.
3. **Index year: partly a cause of censoring, not of *C. diff*.** Most of its
   effect on outcomes runs through shorter follow-up for 2010 starters. That is
   handled by the competing-risk estimator and by S6, not by the PS. It is still
   a plausible common cause through secular trends, so it is kept.
4. **Outpatient visit days: possible collider.** If health-seeking behaviour
   and illness severity both raise visit counts, and both separately affect
   the drug choice and *C. diff* (M-bias), adjusting for it could open a path.
   M-bias is usually small next to the confounding it removes, so it is kept.
5. **Prior antibiotic (metronidazole part): may stand in for a past
   *C. diff*.** A metronidazole fill can mean an uncoded prior infection
   (protocol Section 6). It is then a very strong cause of *C. diff*
   recurrence. It is still a pre-index common cause, so adjusting for it is
   correct, but its meaning is mixed.
6. **Race and sex in DE-SynPUF.** Both are synthetic, with their links to
   other variables altered by CMS. They are kept for completeness of the
   emulation; real-data conclusions would not rest on them.

No covariate is a mediator or a consequence of treatment, because all are
measured before index (validation checks `lookback_window_ends_before_index`,
`covariate_claims_before_index`, `chronic_flags_from_prior_year`).

**Known confounders that are not measured** (absorbed into U):
- over-the-counter PPI/H2RA use;
- nursing-home residence;
- systemic glucocorticoids;
- antiplatelet drugs such as clopidogrel, and NSAIDs, which are in Part D but
  not on the Section 3 list;
- inpatient antibiotics;
- laboratory values.

Clopidogrel, NSAIDs and glucocorticoids *are* in Part D and could be added in a
future protocol version; they are not added now because the protocol is frozen.
