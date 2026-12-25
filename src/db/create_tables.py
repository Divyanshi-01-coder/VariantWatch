import sqlite3

conn = sqlite3.connect("variantwatch.db")
cursor = conn.cursor()

cursor.execute("""
CREATE TABLE IF NOT EXISTS variants (
    variant_id INTEGER PRIMARY KEY AUTOINCREMENT,
    variant_key TEXT UNIQUE NOT NULL,
    chromosome TEXT NOT NULL,
    position INTEGER NOT NULL,
    reference_allele TEXT NOT NULL,
    alternate_allele TEXT NOT NULL,
    genome_assembly TEXT NOT NULL
)
""")
cursor.execute("""
CREATE TABLE IF NOT EXISTS clinvar_snapshots (
    snapshot_id INTEGER PRIMARY KEY AUTOINCREMENT,
    variant_id INTEGER NOT NULL,
    snapshot_date TEXT NOT NULL,
    clinvar_variation_id TEXT NOT NULL,
    clinical_significance TEXT,
    review_status TEXT,
    condition_name TEXT,
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id),
    UNIQUE (variant_id, snapshot_date, clinvar_variation_id)
)
""")
cursor.execute("""
CREATE TABLE IF NOT EXISTS population_freq (
    frequency_id INTEGER PRIMARY KEY AUTOINCREMENT,
    variant_id INTEGER NOT NULL,
    population_name TEXT NOT NULL,
    allele_frequency REAL,
    source_database TEXT,
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id),
    UNIQUE (variant_id, population_name, source_database)
)
""")
cursor.execute("""
CREATE TABLE IF NOT EXISTS reclassification_alerts (
    alert_id INTEGER PRIMARY KEY AUTOINCREMENT,
    variant_id INTEGER NOT NULL,
    old_classification TEXT,
    new_classification TEXT,
    old_snapshot_date TEXT,
    new_snapshot_date TEXT,
    alert_status TEXT DEFAULT 'New',
    created_at TEXT DEFAULT CURRENT_TIMESTAMP,
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id)
)
""")
conn.commit()
conn.close()

print("Variants table created successfully!")