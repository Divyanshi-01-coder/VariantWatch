"""Core SQLite queries for VariantWatch (history, LAG() diffs, VUS, alerts)."""

from __future__ import annotations

from typing import Dict, List, Optional

from src.db.database import get_connection


def get_variant_history(variant_key: str) -> List[Dict[str, object]]:
    """Return chronological snapshot history for one variant_key."""
    conn = get_connection()
    try:
        rows = conn.execute(
            """
            SELECT
                v.variant_key,
                s.clinvar_variation_id,
                s.snapshot_date,
                s.gene_symbol,
                s.clinical_significance,
                s.review_status,
                s.condition_name,
                s.phenotype_list,
                s.last_evaluated
            FROM variants v
            JOIN clinvar_snapshots s
                ON v.variant_id = s.variant_id
            WHERE v.variant_key = ?
            ORDER BY
                CASE WHEN s.snapshot_date = 'latest' THEN '9999-99'
                     ELSE s.snapshot_date END
            """,
            (variant_key,),
        ).fetchall()
        return [dict(row) for row in rows]
    finally:
        conn.close()


def get_classification_changes(limit: int = 500) -> List[Dict[str, object]]:
    """Detect longitudinal classification flips using SQL LAG() window function."""
    conn = get_connection()
    try:
        rows = conn.execute(
            """
            SELECT
                variant_key,
                gene_symbol,
                clinvar_variation_id,
                snapshot_date,
                previous_snapshot_date,
                previous_classification,
                clinical_significance
            FROM (
                SELECT
                    v.variant_key,
                    s.gene_symbol,
                    s.clinvar_variation_id,
                    s.snapshot_date,
                    s.clinical_significance,
                    LAG(s.snapshot_date) OVER (
                        PARTITION BY v.variant_id, s.clinvar_variation_id
                        ORDER BY CASE WHEN s.snapshot_date = 'latest' THEN '9999-99'
                                      ELSE s.snapshot_date END
                    ) AS previous_snapshot_date,
                    LAG(s.clinical_significance) OVER (
                        PARTITION BY v.variant_id, s.clinvar_variation_id
                        ORDER BY CASE WHEN s.snapshot_date = 'latest' THEN '9999-99'
                                      ELSE s.snapshot_date END
                    ) AS previous_classification
                FROM variants v
                JOIN clinvar_snapshots s
                    ON v.variant_id = s.variant_id
            )
            WHERE previous_classification IS NOT NULL
              AND clinical_significance != previous_classification
            ORDER BY
                CASE WHEN snapshot_date = 'latest' THEN '9999-99'
                     ELSE snapshot_date END DESC
            LIMIT ?
            """,
            (limit,),
        ).fetchall()
        return [dict(row) for row in rows]
    finally:
        conn.close()


def get_vus_by_gene(gene_symbol: Optional[str] = None, limit: int = 500) -> List[Dict[str, object]]:
    """Return latest VUS records, optionally filtered by gene."""
    conn = get_connection()
    try:
        query = """
            SELECT
                v.variant_key,
                s.gene_symbol,
                s.snapshot_date,
                s.clinical_significance,
                s.review_status,
                s.clinvar_variation_id
            FROM variants v
            JOIN clinvar_snapshots s
                ON v.variant_id = s.variant_id
            WHERE s.clinical_significance IN ('VUS', 'Uncertain significance')
        """
        params: List[object] = []
        if gene_symbol:
            query += " AND UPPER(s.gene_symbol) = ?"
            params.append(gene_symbol.strip().upper())

        query += """
            ORDER BY
                CASE WHEN s.snapshot_date = 'latest' THEN '9999-99'
                     ELSE s.snapshot_date END DESC
            LIMIT ?
        """
        params.append(limit)
        rows = conn.execute(query, params).fetchall()
        return [dict(row) for row in rows]
    finally:
        conn.close()
