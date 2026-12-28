"""Unified VariantWatch FastAPI backend (Person 1 + Person 2 merged)."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import Optional
from uuid import uuid4

from fastapi import FastAPI, File, HTTPException, Query, UploadFile

from src.db.database import get_connection
from src.db.queries import get_classification_changes, get_variant_history
from src.ingest.common import standardize_clinical_sig
from src.ingest.parse_vcf import parse_vcf
from src.rules.acmg_rules import evaluate_variant

app = FastAPI(
    title="VariantWatch API",
    description="Zero-PHI ClinVar VUS Reclassification & South Asian Allele-Frequency Monitor",
    version="1.0.0",
)


def _norm_sig(value: object) -> str:
    raw = str(value or "").strip()
    if raw in {"Pathogenic", "Benign", "VUS", "Conflicting", "Other"}:
        return raw
    return standardize_clinical_sig(raw)


@app.get("/")
def home():
    return {"message": "VariantWatch API is running!"}


@app.get("/stats")
def stats():
    conn = get_connection()
    try:
        variants = conn.execute("SELECT COUNT(*) FROM variants").fetchone()[0]
        snapshots = conn.execute("SELECT COUNT(*) FROM clinvar_snapshots").fetchone()[0]
        freqs = conn.execute("SELECT COUNT(*) FROM population_freq").fetchone()[0]
        vus = conn.execute(
            """
            SELECT COUNT(*) FROM clinvar_snapshots
            WHERE clinical_significance IN ('VUS', 'Uncertain significance')
            """
        ).fetchone()[0]
        return {
            "total_variants": int(variants),
            "total_snapshots": int(snapshots),
            "total_population_freq_rows": int(freqs),
            "total_vus_records": int(vus),
        }
    finally:
        conn.close()


@app.get("/vus")
def get_vus(gene: Optional[str] = Query(None), limit: int = Query(100, ge=1, le=2000)):
    conn = get_connection()
    try:
        sql = """
            SELECT v.variant_key, s.gene_symbol, s.snapshot_date,
                   s.clinical_significance, s.review_status
            FROM variants v
            JOIN clinvar_snapshots s ON v.variant_id = s.variant_id
            WHERE s.clinical_significance IN ('VUS', 'Uncertain significance')
        """
        params = []
        if gene:
            sql += " AND UPPER(s.gene_symbol) = ?"
            params.append(gene.strip().upper())
        sql += " LIMIT ?"
        params.append(limit)
        rows = conn.execute(sql, params).fetchall()
        return [dict(row) for row in rows]
    finally:
        conn.close()


@app.get("/changes")
def list_changes(limit: int = Query(200, ge=1, le=5000)):
    """Return longitudinal ClinVar flips detected via SQL LAG()."""
    return get_classification_changes(limit=limit)


@app.get("/variants/{variant_key}")
def get_variant(variant_key: str):
    conn = get_connection()
    try:
        row = conn.execute(
            """
            SELECT v.*, s.clinvar_variation_id, s.gene_symbol,
                   s.clinical_significance, s.review_status,
                   s.condition_name, s.last_evaluated
            FROM variants v
            JOIN clinvar_snapshots s ON v.variant_id = s.variant_id
            WHERE v.variant_key = ?
            ORDER BY CASE WHEN s.snapshot_date = 'latest' THEN '9999-99'
                          ELSE s.snapshot_date END DESC
            LIMIT 1
            """,
            (variant_key,),
        ).fetchone()
        if row is None:
            raise HTTPException(404, "Variant not found")
        return dict(row)
    finally:
        conn.close()


@app.get("/variant/{variant_key}/history")
def variant_history(variant_key: str):
    rows = get_variant_history(variant_key)
    if not rows:
        raise HTTPException(404, "Variant history not found")
    return rows


@app.post("/upload-vcf")
async def upload_vcf(file: UploadFile = File(...)):
    filename = (file.filename or "").lower()
    if not filename.endswith((".vcf", ".vcf.gz")):
        raise HTTPException(400, "Upload a .vcf or .vcf.gz file")

    suffix = ".vcf.gz" if filename.endswith(".vcf.gz") else ".vcf"
    batch_id = str(uuid4())
    temp_path: Optional[Path] = None
    conn = get_connection()

    try:
        content = await file.read()
        with NamedTemporaryFile(delete=False, suffix=suffix) as temp:
            temp.write(content)
            temp_path = Path(temp.name)

        keys = parse_vcf(temp_path)
        saved = 0
        skipped = 0
        summary_counter: Counter = Counter()

        for key in keys:
            rows = conn.execute(
                """
                SELECT s.variant_id, s.snapshot_date, s.clinical_significance,
                       s.clinvar_variation_id
                FROM variants v
                JOIN clinvar_snapshots s ON v.variant_id = s.variant_id
                WHERE v.variant_key = ?
                ORDER BY CASE WHEN s.snapshot_date = 'latest' THEN '9999-99'
                              ELSE s.snapshot_date END
                """,
                (key,),
            ).fetchall()

            if not rows:
                skipped += 1
                continue

            old = dict(rows[0])
            new = dict(rows[-1])
            old_row = {
                "clinical_sig": _norm_sig(old["clinical_significance"]),
                "snapshot_date": old["snapshot_date"],
            }
            new_row = {
                "clinical_sig": _norm_sig(new["clinical_significance"]),
                "snapshot_date": new["snapshot_date"],
            }

            freq = conn.execute(
                """
                SELECT
                    MAX(CASE WHEN LOWER(population_name) = 'global'
                        THEN allele_frequency END) AS af_global,
                    MAX(CASE WHEN UPPER(population_name) = 'SAS'
                        THEN allele_frequency END) AS af_sas
                FROM population_freq p
                JOIN variants v ON p.variant_id = v.variant_id
                WHERE v.variant_key = ?
                """,
                (key,),
            ).fetchone()

            freq_row = dict(freq) if freq else None
            result = evaluate_variant(
                old_row,
                new_row,
                freq_row,
                variation_id=new["clinvar_variation_id"],
            )

            if result["alert_type"] == "NO_CHANGE" and not result["triggered_rules"]:
                continue

            conn.execute(
                """
                INSERT INTO reclassification_alerts (
                    variant_id, batch_id, old_classification, new_classification,
                    old_snapshot_date, new_snapshot_date, alert_type,
                    triggered_rules, clinvar_url, af_global, af_sas
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    new["variant_id"],
                    batch_id,
                    result["old_sig"],
                    result["new_sig"],
                    old["snapshot_date"],
                    new["snapshot_date"],
                    result["alert_type"],
                    result["triggered_rules"],
                    result["clinvar_url"],
                    freq_row.get("af_global") if freq_row else None,
                    freq_row.get("af_sas") if freq_row else None,
                ),
            )
            summary_counter[result["alert_type"]] += 1
            saved += 1

        conn.commit()
        return {
            "batch_id": batch_id,
            "variants_found": len(keys),
            "alerts_saved": saved,
            "unmatched_variants": skipped,
            "alerts_summary": dict(summary_counter),
        }
    except Exception as exc:
        conn.rollback()
        raise HTTPException(500, str(exc))
    finally:
        conn.close()
        if temp_path and temp_path.exists():
            temp_path.unlink()


@app.get("/alerts/{batch_id}")
def get_alerts(
    batch_id: str,
    gene: Optional[str] = Query(None),
    alert_type: Optional[str] = Query(None),
    max_af_sas: Optional[float] = Query(None, ge=0.0, le=1.0),
):
    conn = get_connection()
    try:
        sql = """
            SELECT
                a.*,
                v.variant_key,
                (
                    SELECT s.gene_symbol
                    FROM clinvar_snapshots s
                    WHERE s.variant_id = v.variant_id
                      AND s.gene_symbol IS NOT NULL
                    ORDER BY CASE WHEN s.snapshot_date = 'latest' THEN '9999-99'
                                  ELSE s.snapshot_date END DESC
                    LIMIT 1
                ) AS gene_symbol
            FROM reclassification_alerts a
            JOIN variants v ON v.variant_id = a.variant_id
            WHERE a.batch_id = ?
        """
        params = [batch_id]

        if gene:
            sql += """
                AND EXISTS (
                    SELECT 1 FROM clinvar_snapshots s2
                    WHERE s2.variant_id = v.variant_id
                      AND UPPER(s2.gene_symbol) = ?
                )
            """
            params.append(gene.strip().upper())

        if alert_type:
            sql += " AND UPPER(a.alert_type) = ?"
            params.append(alert_type.strip().upper())

        if max_af_sas is not None:
            sql += " AND a.af_sas IS NOT NULL AND a.af_sas <= ?"
            params.append(max_af_sas)

        sql += " ORDER BY a.created_at DESC, a.alert_id DESC"
        rows = conn.execute(sql, params).fetchall()
        return [dict(row) for row in rows]
    finally:
        conn.close()
