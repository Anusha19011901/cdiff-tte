# PPI vs H2RA: a target trial emulation in Medicare claims

![tests](https://github.com/Anusha19011901/cdiff-tte/actions/workflows/tests.yaml/badge.svg)

Work in progress.

## Data

The analysis uses CMS DE-SynPUF Sample 1 (synthetic Medicare claims, 2008–2010).
Data files are not committed. To rebuild `data/raw/` from scratch (about 3 GB,
including the CMS documentation PDFs), run:

```bash
bash scripts/download_synpuf.sh
```

The script downloads from CMS, unzips, and checks each CSV against a recorded
SHA-256 checksum.
