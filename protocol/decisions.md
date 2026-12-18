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
