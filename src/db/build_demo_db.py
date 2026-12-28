"""Build a tiny, GitHub-safe demo database for Streamlit Cloud & one-click testing.

Pulls a real subset from your full local variantwatch_v2.db:
  - All 500 variants from data/processed/sample_2021_vus.vcf (plus their gnomAD v4 AFs)
  - Up to 200 real UPGRADE variants (VUS -> Pathogenic)
  - Up to 200 real DOWNGRADE variants (VUS -> Benign)
  - Up to 100 real CONFLICT variants (VUS -> Conflicting)

Saves:
  - demo_data/demo_variantwatch.db   (typically < 1 MB, safe for GitHub!)
  - demo_data/sample_2021_vus.vcf    (tiny ~25 KB file for the 'Try Demo VCF' button)

Run locally (after src.db.load_snapshots):
    python -m src.db.build_demo_db
"""

from __future__ import annotations

import shutil
import sqlite3
from pathlib import Path
from typing import Set

from src.ingest.parse_vcf import parse_vcf

PROJECT_ROOT = Path(__file__).resolve().parents[2]
FULL_DB = PROJECT_ROOT / "variantwatch_v2.db"
SCHEMA_PATH = Path(__file__).resolve().parent / "schema.sql"
DEMO_DIR = PROJECT_ROOT / "demo_data"
DEMO_DB = DEMO_DIR / "demo_variantwatch.db"
SOURCE_VCF = PROJECT_ROOT / "data" / "processed" / "sample_2021_vus.vcf"
DEMO_VCF = DEMO_DIR / "sample_2021_vus.vcf"


def _select_variant_ids(src_conn: sqlite3.Connection) -> Set[int]:
    """Select all 500 test-VCF variants plus real UPGRADE/DOWNGRADE/CONFLICT examples."""
    selected: Set[int] = set()

    if SOURCE_VCF.exists():
        keys = parse_vcf(SOURCE_VCF)
        for key in keys:
            row = src_conn.execute(
                "SELECT variant_id FROM variants WHERE variant_key = ?", (key,)
            ).fetchone()
            if row:
                selected.add(int(row[0]))

    # Add real historical flips across cancer/cardiac genes so demo charts look rich
    flip_queries = [
        ("Pathogenic", 200),
        ("Benign", 200),
        ("Conflicting", 100),
    ]
    for new_sig, limit in flip_queries:
        rows = src_conn.execute(
            """
            SELECT DISTINCT a.variant_id
            FROM clinvar_snapshots a
            JOIN clinvar_snapshots b ON a.variant_id = b.variant_id
            WHERE a.snapshot_date = '2021-01' AND a.clinical_significance = 'VUS'
              AND b.snapshot_date = 'latest' AND b.clinical_significance = ?
            LIMIT ?
            """,
            (new_sig, limit),
        ).fetchall()
        for row in rows:
            selected.add(int(row[0]))

    return selected


def build_demo_db() -> Path:
    if not FULL_DB.exists():
        raise FileNotFoundError(
            f"Full database not found at {FULL_DB}. Run: python -m src.db.load_snapshots"
        )

    DEMO_DIR.mkdir(parents=True, exist_ok=True)
    if DEMO_DB.exists():
        DEMO_DB.unlink()

    src_conn = sqlite3.connect(FULL_DB)
    dst_conn = sqlite3.connect(DEMO_DB)

    try:
        dst_conn.executescript(SCHEMA_PATH.read_text(encoding="utf-8"))
        selected_ids = sorted(_select_variant_ids(src_conn))
        if not selected_ids:
            raise ValueError("No variants selected for demo DB.")

        placeholders = ",".join("?" for _ in selected_ids)

        # Copy variants
        variants_rows = src_conn.execute(
            f"""
            SELECT variant_id, variant_key, chromosome, position,
                   reference_allele, alternate_allele, genome_assembly, rs_id
            FROM variants
            WHERE variant_id IN ({placeholders})
            """,
            selected_ids,
        ).fetchall()
        dst_conn.executemany(
            """
            INSERT INTO variants (
                variant_id, variant_key, chromosome, position,
                reference_allele, alternate_allele, genome_assembly, rs_id
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
            """,
            variants_rows,
        )

        # Copy snapshots
        snap_rows = src_conn.execute(
            f"""
            SELECT variant_id, snapshot_date, clinvar_variation_id, gene_symbol,
                   clinical_significance, review_status, condition_name,
                   phenotype_list, last_evaluated, somatic_clinical_impact, oncogenicity
            FROM clinvar_snapshots
            WHERE variant_id IN ({placeholders})
            """,
            selected_ids,
        ).fetchall()
        dst_conn.executemany(
            """
            INSERT OR IGNORE INTO clinvar_snapshots (
                variant_id, snapshot_date, clinvar_variation_id, gene_symbol,
                clinical_significance, review_status, condition_name,
                phenotype_list, last_evaluated, somatic_clinical_impact, oncogenicity
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            snap_rows,
        )

        # Copy gnomAD population frequencies
        freq_rows = src_conn.execute(
            f"""
            SELECT variant_id, population_name, allele_frequency, source_database
            FROM population_freq
            WHERE variant_id IN ({placeholders})
            """,
            selected_ids,
        ).fetchall()
        dst_conn.executemany(
            """
            INSERT OR IGNORE INTO population_freq (
                variant_id, population_name, allele_frequency, source_database
            ) VALUES (?, ?, ?, ?)
            """,
            freq_rows,
        )

        dst_conn.commit()
        size_kb = DEMO_DB.stat().st_size / 1024
        print(f"[done] Built {DEMO_DB} ({size_kb:.1f} KB)")
        print(
            f"       variants: {len(variants_rows):,} | "
            f"snapshots: {len(snap_rows):,} | "
            f"population_freq: {len(freq_rows):,}"
        )

        if SOURCE_VCF.exists():
            shutil.copy2(SOURCE_VCF, DEMO_VCF)
            print(f"[done] Copied {DEMO_VCF}")

        return DEMO_DB
    finally:
        src_conn.close()
        dst_conn.close()


if __name__ == "__main__":
    build_demo_db()
