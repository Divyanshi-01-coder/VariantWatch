
from fastapi import FastAPI
import sqlite3

app = FastAPI(
    title="VariantWatch API",
    description="ClinVar Variant Tracking System",
    version="1.0"
)

DB_FILE = "variantwatch_v2.db"


def get_db():
    conn = sqlite3.connect(DB_FILE)
    conn.row_factory = sqlite3.Row
    return conn


@app.get("/")
def home():
    return {"message": "VariantWatch API is running!"}


@app.get("/stats")
def stats():
    conn = get_db()

    variants = conn.execute(
        "SELECT COUNT(*) FROM variants"
    ).fetchone()[0]

    vus = conn.execute("""
        SELECT COUNT(*) FROM clinvar_snapshots
        WHERE clinical_significance = 'Uncertain significance'
    """).fetchone()[0]

    conn.close()

    return {
        "total_variants": variants,
        "total_vus": vus
    }


@app.get("/vus")
def get_vus():
    conn = get_db()

    rows = conn.execute("""
        SELECT v.variant_key, s.gene_symbol,
               s.clinical_significance, s.review_status
        FROM variants v
        JOIN clinvar_snapshots s
        ON v.variant_id = s.variant_id
        WHERE s.clinical_significance = 'Uncertain significance'
        LIMIT 100
    """).fetchall()

    conn.close()

    return [dict(row) for row in rows]


@app.get("/variants/{variant_key}")
def get_variant(variant_key: str):
    conn = get_db()

    row = conn.execute("""
        SELECT v.*, s.clinvar_variation_id,
               s.clinical_significance, s.review_status,
               s.condition_name, s.last_evaluated
        FROM variants v
        JOIN clinvar_snapshots s
        ON v.variant_id = s.variant_id
        WHERE v.variant_key = ?
    """, (variant_key,)).fetchone()

    conn.close()

    if row is None:
        return {"error": "Variant not found"}

    return dict(row)
