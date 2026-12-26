import sqlite3
import pandas as pd

DB_FILE = "variantwatch_v2.db"
LATEST_SNAPSHOT = "2026-12-25"


def get_vus_variants():
    conn = sqlite3.connect(DB_FILE)

    query = """
    SELECT
        v.variant_key,
        s.gene_symbol,
        s.clinvar_variation_id,
        s.clinical_significance,
        s.review_status,
        s.last_evaluated,
        s.condition_name,
        s.snapshot_date
    FROM variants v
    JOIN clinvar_snapshots s
    ON v.variant_id = s.variant_id
    WHERE s.clinical_significance = 'Uncertain significance'
    AND s.snapshot_date = ?
    """

    df = pd.read_sql_query(
        query,
        conn,
        params=(LATEST_SNAPSHOT,)
    )

    conn.close()
    return df


if __name__ == "__main__":
    vus_data = get_vus_variants()

    print("Snapshot:", LATEST_SNAPSHOT)
    print("Total VUS records:", len(vus_data))
    print(vus_data.head(10).to_string(index=False))
