# VariantWatch

When someone gets a clinical genetic test back, a lot of variants end up marked as **VUS** (Variant of Uncertain Significance) — basically "we found a change, but there isn't enough evidence yet to say if it's harmful or harmless."

The problem is that databases like ClinVar and gnomAD keep updating, while old patient reports usually sit untouched unless a doctor asks for a manual re-check. We built VariantWatch as a small, privacy-safe tool to track those shifts automatically. It only reads variant coordinates (`chr:pos:ref:alt` on `GRCh38`) and ignores VCF headers and patient genotype columns completely.

Live demo: `<LIVE_APP_URL>`

> Note: This is a student research prototype using ACMG-inspired rules for triage and learning. It is not meant for clinical diagnosis.

## What we found (2021-01 to late 2026)

We ran a backtest across 20 well-known clinical genes (`BRCA1`, `BRCA2`, `TP53`, `MLH1`, `MSH2`, `MSH6`, `PMS2`, `PTEN`, `APC`, `MUTYH`, `MYBPC3`, `MYH7`, `LDLR`, `SCN5A`, `CFTR`, `RB1`, `VHL`, `RET`, `ATM`, `PALB2`) using archived NCBI ClinVar releases:

- Unique `GRCh38` variants loaded: 159,220 (233,015 snapshot rows total)
- `2021-01` VUS variants matched to `latest`: 33,554
- Changed status by late 2026: **12,279 (36.59%)**
  - Upgraded to Pathogenic / Likely Pathogenic: 401
  - Downgraded to Benign / Likely Benign: 731
  - Moved to Conflicting classifications: 11,147
  - Still VUS: 21,275
- Genes with the most changes: `BRCA2` (3,607), `BRCA1` (1,916), `MSH2` (1,002), `ATM` (883), `MSH6` (870)

We also queried our 500-variant test VCF (`sample_2021_vus.vcf`) against the live gnomAD v4 GraphQL API (`exome` + `genome` counts combined). 313 variants were present in gnomAD v4, and **236 of those (75.4%) had `AF_sas = 0.0`**. That does *not* automatically mean they are pathogenic — South Asian cohorts are still underrepresented in global reference sets, so absence can mean either rarity or missing sampling.

![Baseline VUS Outcomes](benchmark/output/vus_outcomes.png)
![Top Genes With Reclassified VUS](benchmark/output/top_genes_reclassified.png)

## How it works

1. `src/ingest/fetch_clinvar.py` downloads monthly NCBI ClinVar `variant_summary` archives, filters to `GRCh38` and our 20-gene panel, standardizes labels into four buckets (`Pathogenic`, `Benign`, `VUS`, `Conflicting`), and deduplicates by keeping the highest `ReviewStatus`.
2. `src/ingest/parse_vcf.py` parses `.vcf` / `.vcf.gz` files using columns 1–5 only (dropping patient metadata and genotypes) and splits multi-allelic `ALT` rows into normalized `GRCh38:{chrom}:{pos}:{ref}:{alt}` keys.
3. `src/ingest/fetch_population_freq.py` queries gnomAD v4 for global and South Asian (`sas`) frequencies by pooling allele counts: `(AC_exome + AC_genome) / (AN_exome + AN_genome)`.
4. `src/rules/acmg_rules.py` applies deterministic rules (`UPGRADE`, `DOWNGRADE`, `CONFLICT`, `EARLY_WARNING`, `NO_CHANGE`) with direct NCBI ClinVar links. No LLM is used to assign classifications.
5. `src/db/` stores everything in four indexed SQLite tables (`variants`, `clinvar_snapshots`, `population_freq`, `reclassification_alerts`) and tracks history using SQL `LAG()`.
6. `src/api/main.py` exposes FastAPI endpoints (`/stats`, `/vus`, `/changes`, `/upload-vcf`, `/alerts/{batch_id}`, `/variant/{variant_key}/history`).
7. `src/ui/app.py` serves the Streamlit dashboard. If the full local database isn't present, it automatically falls back to `demo_data/demo_variantwatch.db` (788 KB; 885 variants, 1,761 snapshots, 626 gnomAD rows) so the app runs out of the box.

## Run it locally

```bash
pip install -r requirements.txt
pytest -v
streamlit run src/ui/app.py
```

By default, that opens in demo mode using `demo_data/demo_variantwatch.db`. To rebuild the full 159,220-variant local database:

```bash
python -m src.ingest.fetch_clinvar --snapshots 2021-01 latest --delete-raw
python -m src.ingest.parse_vcf --make-test-vcf --snapshot 2021-01 --limit 500
python -m src.ingest.fetch_population_freq --vcf data/processed/sample_2021_vus.vcf --limit 500
python -m benchmark.run_backtest --from-snapshot 2021-01 --to-snapshot latest
python -m src.db.load_snapshots
```

To run the FastAPI server separately (interactive docs at `/docs`):

```bash
uvicorn src.api.main:app --reload
```

All 20 automated tests (`pytest -v`) cover normalization, ClinVar filtering/deduplication, multi-allelic zero-PHI VCF parsing, gnomAD count pooling, rule branches, classification helpers, SQLite loading, and `LAG()` history queries.

## Things that broke (and how we fixed them)

- **NCBI archive paths:** Older ClinVar snapshots like `2021-01` returned 404 from `/archive/` directly because NCBI nests older years under `/archive/{year}/`. Updated the downloader to check yearly folders first and reuse already-downloaded files.
- **Slow file parsing:** Processing the 439 MB `variant_summary_latest.txt.gz` with `pandas.apply()` stalled, so we rewrote that step as a plain Python streaming reader with set lookups and added `--delete-raw` to avoid filling disk space.
- **Silent gnomAD API misses:** Our first GraphQL query used `variant_id` instead of camelCase `variantId`, returning 0/200 matches without throwing an exception. Fixed the query argument and added logging for non-"not found" API errors.
- **Loader metadata:** During merge, `load_snapshots.py` was dropping `gene_symbol` and setting `clinvar_variation_id` to `"0"`. Fixed it to carry both through from `variants.csv` and switched to `executemany()` bulk inserts.

## Current limitations

- Limited to 20 clinical genes rather than the full exome.
- Only compares two snapshots (`2021-01` and `latest`). Adding yearly intermediate snapshots (`2022`–`2025`) would show *when* each variant flipped.
- Rules are simple ACMG-inspired frequency and ClinVar-change heuristics — no functional assays, segregation data, splice predictors, or `AlphaMissense` scores yet.
- Population frequency data currently covers the 500-variant test VCF from gnomAD v4; future work includes integrating Indian reference datasets (e.g., IndiGen / GenomeIndia under proper access governance) and moving from SQLite to PostgreSQL.

## Team

Built by two 2nd-year bioinformatics students as an open-source portfolio project:
- Data ingestion, zero-PHI VCF parsing, gnomAD v4 fetcher, rule engine, backtest, and unit tests
- SQLite schema, bulk loader, `LAG()` queries, FastAPI backend, Streamlit dashboard, and integration tests

Data sources: [NCBI ClinVar](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/) and [gnomAD v4](https://gnomad.broadinstitute.org/).
