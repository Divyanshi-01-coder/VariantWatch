from src.db.database import get_connection

columns = {
    "batch_id": "TEXT",
    "alert_type": "TEXT",
    "triggered_rules": "TEXT",
    "clinvar_url": "TEXT",
    "af_global": "REAL",
    "af_sas": "REAL"
}

conn = get_connection()
cur = conn.cursor()

existing = {
    row[1] for row in cur.execute(
        "PRAGMA table_info(reclassification_alerts)"
    )
}

for name, datatype in columns.items():
    if name not in existing:
        cur.execute(
            f"ALTER TABLE reclassification_alerts ADD COLUMN {name} {datatype}"
        )

cur.execute("""
CREATE INDEX IF NOT EXISTS idx_alerts_batch
ON reclassification_alerts(batch_id)
""")

conn.commit()
conn.close()
print("Database migration ready.")
