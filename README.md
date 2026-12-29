# VariantWatch
**Built by:** https://github.com/Unnati-Raghuvanshi & https://github.com/Divyanshi-01-coder

**Zero-PHI longitudinal ClinVar VUS reclassification & South Asian allele-frequency monitor.**

When a patient receives a genetic test result, many DNA changes are reported as **Variants of Uncertain Significance (VUS)**. As global and population-specific databases update, static PDF reports go out of date silently. **VariantWatch** ingests anonymized `GRCh38` variant coordinates (`chr:pos:ref:alt` — zero patient names or genotypes), compares historical NCBI ClinVar snapshots against live **gnomAD v4** Global and South Asian (`AF_sas`) frequencies, and flags actionable changes using transparent, auditable rules.

> **Disclaimer:** VariantWatch is a research and decision-support prototype using ACMG-inspired screening heuristics. It is **not** a certified clinical diagnostic tool.

---

## Real Backtest Highlights (`2021-01` → `latest`)
Across a **20-gene clinical panel** (`BRCA1`, `BRCA2`, `TP53`, `MLH1`, `MSH2`, `MSH6`, `PMS2`, `PTEN`, `APC`, `MUTYH`, `MYBPC3`, `MYH7`, `LDLR`, `SCN5A`, `CFTR`, `RB1`, `VHL`, `RET`, `ATM`, `PALB2`):

- **159,220** unique `GRCh38` variants | **233,015** ClinVar snapshot rows loaded
- **33,554** baseline `2021-01` VUS variants matched to `latest`
- **12,279 (36.59%)** changed classification status:
  - **401** upgraded to **Pathogenic / Likely Pathogenic** (`UPGRADE`)
  - **731** downgraded to **Benign / Likely Benign** (`DOWNGRADE`)
  - **11,147** moved to **Conflicting classifications** (`CONFLICT`)
  - **21,275** remained VUS (`NO_CHANGE`)
- **Top genes with reclassified VUS:** `BRCA2` (3,607), `BRCA1` (1,916), `MSH2` (1,002), `ATM` (883), `MSH6` (870)
- **Live gnomAD v4 South Asian subset (500-variant test VCF):** **313** observed in gnomAD v4; **236 of 313 (75.4%)** had `AF_sas = 0.0` (absent in South Asian controls — highlighting both rarity and underrepresentation).

![Baseline VUS Outcomes](benchmark/output/vus_outcomes.png)
![Top Genes With Reclassified VUS](benchmark/output/top_genes_reclassified.png)

---

## Architecture
```text
variantwatch/
├── src/
│   ├── ingest/
│   │   ├── common.py                  # 20-gene panel, variant_key normalizer, sig cleaner
│   │   ├── fetch_clinvar.py           # Fast streaming NCBI ClinVar archive downloader/filter
│   │   ├── parse_vcf.py               # Zero-PHI .vcf/.vcf.gz parser & synthetic test VCF builder
│   │   └── fetch_population_freq.py   # Live gnomAD v4 GraphQL API (combined exome+genome AF)
│   ├── rules/
│   │   ├── acmg_rules.py              # Deterministic ACMG-inspired rule engine + ClinVar URLs
│   │   └── classification_utils.py    # Normalization helpers for ClinVar label text
│   ├── db/
│   │   ├── schema.sql                 # 4 relational tables + indexes
│   │   ├── database.py                # Cross-platform SQLite connection (pathlib)
│   │   ├── create_tables.py           # Applies schema.sql idempotently
│   │   ├── load_snapshots.py          # Fast executemany() CSV bulk loader
│   │   └── queries.py                 # History & SQL LAG() change-detection queries
│   ├── api/
│   │   └── main.py                    # FastAPI: /stats, /vus, /changes, /upload-vcf, /alerts/{batch_id}, /variant/{key}/history
│   └── ui/
│       └── app.py                     # Streamlit dashboard (VCF upload, AF_sas filters, charts, timeline)
├── benchmark/
│   └── run_backtest.py                # 2021-01 -> latest backtest + Markdown report & PNG charts
└── tests/
    ├── test_ingest_and_rules.py       # 15 unit tests (ingest, VCF, rules, backtest, gnomAD math)
    ├── test_classification.py         # 4 classification normalization tests
    └── test_db_and_api.py             # SQL loading, LAG() query & rule integration tests
```

---

## Quick Start (Windows & macOS)

```bash
# 1. Install dependencies
pip install -r requirements.txt

# 2. Fetch real ClinVar snapshots (auto-deletes big .gz files with --delete-raw)
python -m src.ingest.fetch_clinvar --snapshots 2021-01 latest --delete-raw

# 3. Create a 500-variant anonymous test VCF
python -m src.ingest.parse_vcf --make-test-vcf --snapshot 2021-01 --limit 500

# 4. Fetch live gnomAD v4 Global & South Asian (SAS) allele frequencies
python -m src.ingest.fetch_population_freq --vcf data/processed/sample_2021_vus.vcf --limit 500

# 5. Run historical backtest & generate charts
python -m benchmark.run_backtest --from-snapshot 2021-01 --to-snapshot latest

# 6. Load CSVs into SQLite database
python -m src.db.load_snapshots

# 7. Run all automated tests
pytest -v

# 8. Launch Streamlit dashboard
streamlit run src/ui/app.py

# 9. (Optional) Launch FastAPI backend (Swagger docs at /docs)
uvicorn src.api.main:app --reload
```

---

## Technical Challenges Solved
1. **NCBI ClinVar archive layout:** Older monthly releases (`2021–2024`) live inside `/archive/{year}/`, so `fetch_clinvar.py` checks yearly folders automatically and reuses cached local files.
2. **439 MB streaming performance:** Rewrote `process_clinvar_file()` from slow `pandas.apply()` chunks into a pure-Python line-by-line streaming reader with O(1) gene-panel lookups (runs in seconds with low RAM) + `--delete-raw` disk cleanup.
3. **gnomAD v4 GraphQL API:** Switched from snake_case `variant_id` to camelCase `variantId` and pooled raw counts via `AF = (AC_exome + AC_genome) / (AN_exome + AN_genome)` instead of averaging percentages.
4. **Database integration:** Preserved real `gene_symbol` and `clinvar_variation_id` columns during bulk `executemany()` loading and added SQL indexes on `(variant_id, snapshot_date)`, `gene_symbol`, `clinical_significance`, and `batch_id`.

---

## Honest Limitations (Version 1)
- Covers a focused **20-gene clinical panel** (not whole-exome yet).
- Compares **2 snapshots** (`2021-01` and `latest`); Version 2 adds yearly snapshots (`2022–2025`) to measure exact time-to-reclassification.
- `population_freq.csv` currently covers the 500-variant test VCF via gnomAD v4; absence (`AF_sas = 0`) indicates rarity **and/or** underrepresentation — never proof of pathogenicity on its own.
- Planned Version 2 upgrades: **PostgreSQL + Docker**, `AlphaMissense`/`SpliceAI` scores, grounded PubMed citations, and IndiGen / GenomeIndia controlled-access adapters.
