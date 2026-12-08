#!/usr/bin/env bash
# Rebuild data/raw/ from scratch: CMS DE-SynPUF Sample 1 (8 CSVs) plus the
# three CMS documentation PDFs. Run from anywhere:  bash scripts/download_synpuf.sh
#
# Each CSV is checked against a SHA-256 hash recorded on 2026-12-08, so a
# silent change on the CMS side, or a wrong file, fails loudly.
#
# WATCH OUT: CMS hosts two different files named
# de1_0_2010_beneficiary_summary_file_sample_20.zip.
#   .../statistics-trends-and-reports/synpufs/...         -> contains the Sample 1 CSV (used here;
#                                                            this is the link on the CMS Sample 1 page)
#   .../downloadable-public-use-files/synpufs/downloads/... -> the real Sample 20 (do NOT use)
# See protocol/decisions.md, "Data provenance".

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RAW="$ROOT/data/raw"
DOCS="$RAW/docs"
mkdir -p "$RAW" "$DOCS"
cd "$RAW"

BASE="https://www.cms.gov/research-statistics-data-and-systems/downloadable-public-use-files/synpufs/downloads"
BASE_2010="https://www.cms.gov/research-statistics-data-and-systems/statistics-trends-and-reports/synpufs/downloads"
BIG="http://downloads.cms.gov/files"

ZIPS=(
  "$BASE/de1_0_2008_beneficiary_summary_file_sample_1.zip"
  "$BASE/de1_0_2009_beneficiary_summary_file_sample_1.zip"
  "$BASE_2010/de1_0_2010_beneficiary_summary_file_sample_20.zip"   # mislabeled; contains Sample 1
  "$BASE/de1_0_2008_to_2010_inpatient_claims_sample_1.zip"
  "$BASE/de1_0_2008_to_2010_outpatient_claims_sample_1.zip"
  "$BIG/DE1_0_2008_to_2010_Carrier_Claims_Sample_1A.zip"
  "$BIG/DE1_0_2008_to_2010_Carrier_Claims_Sample_1B.zip"
  "$BIG/DE1_0_2008_to_2010_Prescription_Drug_Events_Sample_1.zip"
)

for url in "${ZIPS[@]}"; do
  zip="$(basename "$url")"
  echo "Downloading $zip"
  curl -fL --retry 3 -o "$zip" "$url"
  unzip -oq "$zip"
  rm "$zip"
done

echo "Downloading CMS documentation"
curl -fL --retry 3 -o "$DOCS/synpuf_data_users_document.pdf" \
  "https://www.cms.gov/research-statistics-data-and-systems/downloadable-public-use-files/synpufs/downloads/synpuf_dug.pdf"
curl -fL --retry 3 -o "$DOCS/synpuf_codebook.pdf" \
  "https://www.cms.gov/files/document/de-10-codebook.pdf-0"
curl -fL --retry 3 -o "$DOCS/synpuf_faq.pdf" \
  "https://www.cms.gov/files/document/de-10-frequently-asked-questions.pdf"

for pdf in "$DOCS"/*.pdf; do
  file "$pdf" | grep -q "PDF document" || { echo "Not a PDF: $pdf" >&2; exit 1; }
done

echo "Verifying CSV checksums"
shasum -a 256 -c <<'EOF'
3a8ca1a6540f5ffa1666e6f051ec0756e2212cda9ff9b4c18f0c1a1594f70fbe  DE1_0_2008_Beneficiary_Summary_File_Sample_1.csv
4676b96e74a13052b9b99e9484ea02ef623c4f6a0a817b574aba1a841132651c  DE1_0_2009_Beneficiary_Summary_File_Sample_1.csv
52b3ed94e13b1dacb0217914ed9dcd504d08491da59e09125fcd5fa423b9eb82  DE1_0_2010_Beneficiary_Summary_File_Sample_1.csv
8e3e8469f7e68d9cb8db0642aa4a7f2fa78004973c28973458a07f122a568681  DE1_0_2008_to_2010_Inpatient_Claims_Sample_1.csv
484382827de3b95c467d61086c7082c17e63e600c4acab109dc4139114d4ded1  DE1_0_2008_to_2010_Outpatient_Claims_Sample_1.csv
bb4f7ffe7187741e049c6a0234410df309be9fe644ec63437070ca6f4d7132d3  DE1_0_2008_to_2010_Carrier_Claims_Sample_1A.csv
d1f704b61c97d866509947f707d42429910ecddce39a8b8f9fd1e06b09f5b1bd  DE1_0_2008_to_2010_Carrier_Claims_Sample_1B.csv
7ad9aa82ecd91bf71742c62ed1721f60653a83479bb27aa7d1521b4577b55075  DE1_0_2008_to_2010_Prescription_Drug_Events_Sample_1.csv
EOF

echo "Done: data/raw/ rebuilt."
