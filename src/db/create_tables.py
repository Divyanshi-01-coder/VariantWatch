
import sqlite3

conn = sqlite3.connect("variantwatch_v2.db")
cursor = conn.cursor()

# 1. Variants table
cursor.execute("""
CREATE TABLE IF NOT EXISTS variants (
    variant_id INTEGER PRIMARY KEY AUTOINCREMENT,
    variant_key TEXT UNIQUE,
    chromosome TEXT,
    position INTEGER,
    reference_allele TEXT,
    alternate_allele TEXT,
    genome_assembly TEXT NOT NULL
)
""")

# 2. ClinVar historical snapshots
cursor.execute("""
CREATE TABLE IF NOT EXISTS clinvar_snapshots (
    snapshot_id INTEGER PRIMARY KEY AUTOINCREMENT,
    variant_id INTEGER NOT NULL,
    snapshot_date TEXT NOT NULL,
    clinvar_variation_id TEXT NOT NULL,
    gene_symbol TEXT,
    clinical_significance TEXT,
    review_status TEXT,
    condition_name TEXT,
    phenotype_list TEXT,
    last_evaluated TEXT,
    somatic_clinical_impact TEXT,
    oncogenicity TEXT,
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id),
    UNIQUE (variant_id, snapshot_date, clinvar_variation_id)
)
""")

# 3. Population frequency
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

# 4. Reclassification alerts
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

print("VariantWatch V2 database tables created successfully!")
