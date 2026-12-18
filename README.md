# PPI vs H2RA: a target trial emulation in Medicare claims

![tests](https://github.com/Anusha19011901/cdiff-tte/actions/workflows/tests.yaml/badge.svg)

## Question

Among Medicare beneficiaries aged 65+ starting acid suppression, does starting a
proton pump inhibitor (PPI), compared with starting a histamine-2 receptor
antagonist (H2RA), change the 365-day risk of *Clostridioides difficile*
infection? The study emulates a randomized trial in claims data (a new-user,
active-comparator design), with death as a competing event. The full protocol,
frozen before any effect estimate, is in [protocol/protocol.md](protocol/protocol.md)
(git tag `protocol-v1`); every judgment call is logged in
[protocol/decisions.md](protocol/decisions.md).

## Target trial (short version)

| Component | Emulation |
|---|---|
| Eligibility | Age 65+; 12 months of Part A, B and D and no HMO in the prior calendar year; no PPI/H2RA, *C. diff* or oral vancomycin in the prior 365 days; alive at index |
| Strategies | Start a PPI vs start an H2RA |
| Time zero | First PPI or H2RA fill in 2009–2010 |
| Follow-up | Until *C. diff*, death, loss of coverage or HMO enrollment, 31 Dec 2010, or day 365 |
| Outcome | ICD-9 00845 in any diagnosis field |
| Contrasts | Intention-to-treat analog (IPTW) and per-protocol (IPTW × IPCW) |
| Analysis | 365-day cumulative incidence with death as a competing event; risk difference and ratio |

## Cohort

| Step | People |
|---|---|
| First PPI/H2RA fill in 2009–2010 | 45,394 |
| Eligible analytic cohort | **11,588** (8,194 PPI, 3,394 H2RA) |
| *C. diff* events within 365 days | **139** (92 PPI, 47 H2RA) |

Counts at every eligibility step, by arm, are in
[outputs/cohort_flow.csv](outputs/cohort_flow.csv); missingness and follow-up
summaries are in [outputs/cohort_summary.csv](outputs/cohort_summary.csv).

## Synthetic-data caveat

DE-SynPUF is fully synthetic. CMS deliberately altered the relationships between
variables and states that analytic inferences to the Medicare population should
not be made. This project demonstrates a target trial emulation workflow; its
estimates are **not** evidence about PPIs.

## Data

The analysis uses CMS DE-SynPUF Sample 1 (synthetic Medicare claims, 2008–2010).
Data files are not committed. The download script fetches the files from CMS,
unzips them (about 3 GB, including the CMS documentation PDFs) and checks each CSV
against a recorded SHA-256 checksum.

## Rebuild

Requires R and [renv](https://rstudio.github.io/renv/).

```bash
bash scripts/download_synpuf.sh          # rebuild data/raw/ from CMS
Rscript -e 'renv::restore()'             # install the locked packages
Rscript -e 'targets::tar_make()'         # load DuckDB, build and validate the cohort
Rscript -e 'testthat::test_dir("tests/testthat")'
```

`tar_make()` stops with an error if the cohort fails any validation check
(one row per person, no covariate on or after index, follow-up within 365 days,
counts matching the frozen protocol).
