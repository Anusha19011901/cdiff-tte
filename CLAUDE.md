# Project rules

## Scope
- Target trial emulation: new users of PPI vs H2RA, outcome C. difficile infection.
- Data: CMS DE-SynPUF synthetic Medicare claims in DuckDB.
- Pipeline: {targets}. Language: R only.
- The protocol lives in `protocol/protocol.md` and overrides anything else, including this file.

## Data
- Never print raw patient-level rows into the chat or commit anything in `data/`.
  Read data only through DuckDB. Aggregate counts and summaries are fine.
- `data/raw/` is rebuilt from scratch by `scripts/download_synpuf.sh`.
- Query the database with dbplyr; `collect()` only at the end of a step.

## Code layout
- Functions live in `R/`, one job per file. The pipeline lives in `_targets.R`.
- Every new function gets a testthat test on small fake data.

## Methods
- Covariates must come from before the index date; nothing on or after it.
- Write estimators (IPTW, IPCW, clone-censor-weight) by hand first, then check
  them against packages (WeightIt, TrialEmulation/ccwr).

## Working style
- Explain the reasoning behind every design choice in plain language; the user
  needs to defend it in interviews. When a choice is made, suggest a line for
  `protocol/decisions.md`.
- Don't commit or push unless asked.
