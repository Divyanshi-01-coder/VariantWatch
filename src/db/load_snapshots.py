"""Fast bulk CSV loader for VariantWatch SQLite database.

Loads Person 1's processed CSVs from data/processed/:
  - variants.csv          (159,220 rows)
  - clinvar_snapshots.csv (233,015 rows)
  - population_freq.csv   (optional; 313 gnomAD v4 rows)

Preserves real ``gene_symbol``, ``clinvar_variation_id``, and ``rs_id`` from
variants.csv so dashboard charts and ClinVar links work accurately.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Optional, Tuple

import pandas as pd

from src.db.create_tables import create_tables
from src.db.database import get_connection

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"


def _clean_str(val: object, default: str = "") -> str:
    if val is None or pd.isna(val):
        return default
    text = str(val).strip()
    if text.endswith(".0") and text[:-2].isdigit():
        text = text[:-2]
    return text if text and text.lower() != "nan" else default


def load_csvs_into_db(processed_dir: Path = DEFAULT_PROCESSED_DIR) -> Dict[str, int]:
    """Load variants, ClinVar snapshots, and optional population frequencies."""
    create_tables()
    processed_dir = Path(processed_dir)

    variants_path = processed_dir / "variants.csv"
    snapshots_path = processed_dir / "clinvar_snapshots.csv"
    population_path = processed_dir / "population_freq.csv"

    if not variants_path.exists() or not snapshots_path.exists():
        raise FileNotFoundError(
            f"Missing variants.csv or clinvar_snapshots.csv inside {processed_dir}"
        )

    variants_df = pd.read_csv(variants_path, dtype=str)
    snapshots_df = pd.read_csv(snapshots_path, dtype=str)
    population_df: Optional[pd.DataFrame] = (
        pd.read_csv(population_path, dtype={"variant_key": str, "source": str})
        if population_path.exists()
        else None
    )

    conn = get_connection()
    cur = conn.cursor()

    try:
        # 1. Bulk insert variants
        variant_rows = [
            (
                _clean_str(r.variant_key),
                _clean_str(r.chrom),
                int(float(r.pos)),
                _clean_str(r.ref),
                _clean_str(r.alt),
                "GRCh38",
                _clean_str(getattr(r, "rs_id", None)) or None,
            )
            for r in variants_df.itertuples(index=False)
        ]
        cur.executemany(
            """
            INSERT OR IGNORE INTO variants
            (variant_key, chromosome, position, reference_allele,
             alternate_allele, genome_assembly, rs_id)
            VALUES (?, ?, ?, ?, ?, ?, ?)
            """,
            variant_rows,
        )

        # Build lookup maps from variants table & CSV (for real gene + variation_id)
        vid_lookup: Dict[str, int] = {
            row["variant_key"]: int(row["variant_id"])
            for row in cur.execute("SELECT variant_key, variant_id FROM variants")
        }
        meta_lookup: Dict[str, Tuple[str, str]] = {
            _clean_str(r.variant_key): (
                _clean_str(getattr(r, "gene", None)),
                _clean_str(getattr(r, "variation_id", None), default="0"),
            )
            for r in variants_df.itertuples(index=False)
        }

        # 2. Bulk insert ClinVar snapshots with real gene_symbol & variation_id
        snap_rows = []
        for r in snapshots_df.itertuples(index=False):
            vkey = _clean_str(r.variant_key)
            vid = vid_lookup.get(vkey)
            if vid is None:
                continue
            gene, var_id = meta_lookup.get(vkey, ("", "0"))
            pheno = _clean_str(getattr(r, "phenotype_list", None))
            snap_rows.append(
                (
                    vid,
                    _clean_str(r.snapshot_date),
                    var_id or "0",
                    gene or None,
                    _clean_str(r.clinical_sig),
                    _clean_str(getattr(r, "review_status", None)) or None,
                    pheno or None,
                    pheno or None,
                    _clean_str(getattr(r, "last_evaluated", None)) or None,
                )
            )
        cur.executemany(
            """
            INSERT OR IGNORE INTO clinvar_snapshots
            (variant_id, snapshot_date, clinvar_variation_id, gene_symbol,
             clinical_significance, review_status, condition_name,
             phenotype_list, last_evaluated)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            snap_rows,
        )

        # 3. Bulk insert population frequencies (global + South Asian)
        if population_df is not None and not population_df.empty:
            freq_rows = []
            for r in population_df.itertuples(index=False):
                vid = vid_lookup.get(_clean_str(r.variant_key))
                if vid is None:
                    continue
                src = _clean_str(getattr(r, "source", "gnomad_r4"), default="gnomad_r4")
                for pop_name, col_val in (
                    ("global", getattr(r, "af_global", None)),
                    ("SAS", getattr(r, "af_sas", None)),
                ):
                    if col_val is None or pd.isna(col_val):
                        continue
                    freq_rows.append((vid, pop_name, float(col_val), src))
            cur.executemany(
                """
                INSERT OR IGNORE INTO population_freq
                (variant_id, population_name, allele_frequency, source_database)
                VALUES (?, ?, ?, ?)
                """,
                freq_rows,
            )

        conn.commit()
        counts = {
            table: int(cur.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0])
            for table in ("variants", "clinvar_snapshots", "population_freq")
        }
        return counts
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()


if __name__ == "__main__":
    result = load_csvs_into_db()
    for tbl, cnt in result.items():
        print(f"{tbl}: {cnt:,}")
    print("CSV import completed.")
