-- VariantWatch Unified SQLite Schema (Person 1 + Person 2 merged)

CREATE TABLE IF NOT EXISTS variants (
    variant_id INTEGER PRIMARY KEY AUTOINCREMENT,
    variant_key TEXT UNIQUE NOT NULL,
    chromosome TEXT,
    position INTEGER,
    reference_allele TEXT,
    alternate_allele TEXT,
    genome_assembly TEXT NOT NULL DEFAULT 'GRCh38',
    rs_id TEXT
);

CREATE TABLE IF NOT EXISTS clinvar_snapshots (
    snapshot_id INTEGER PRIMARY KEY AUTOINCREMENT,
    variant_id INTEGER NOT NULL,
    snapshot_date TEXT NOT NULL,
    clinvar_variation_id TEXT NOT NULL DEFAULT '0',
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
);

CREATE TABLE IF NOT EXISTS population_freq (
    frequency_id INTEGER PRIMARY KEY AUTOINCREMENT,
    variant_id INTEGER NOT NULL,
    population_name TEXT NOT NULL,
    allele_frequency REAL,
    source_database TEXT,
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id),
    UNIQUE (variant_id, population_name, source_database)
);

CREATE TABLE IF NOT EXISTS reclassification_alerts (
    alert_id INTEGER PRIMARY KEY AUTOINCREMENT,
    variant_id INTEGER NOT NULL,
    batch_id TEXT,
    old_classification TEXT,
    new_classification TEXT,
    old_snapshot_date TEXT,
    new_snapshot_date TEXT,
    alert_type TEXT,
    triggered_rules TEXT,
    clinvar_url TEXT,
    af_global REAL,
    af_sas REAL,
    alert_status TEXT DEFAULT 'New',
    created_at TEXT DEFAULT CURRENT_TIMESTAMP,
    FOREIGN KEY (variant_id) REFERENCES variants(variant_id)
);

-- Indexes for fast filtering & historical diff queries
CREATE INDEX IF NOT EXISTS idx_snapshots_variant_date
    ON clinvar_snapshots(variant_id, snapshot_date);
CREATE INDEX IF NOT EXISTS idx_snapshots_gene
    ON clinvar_snapshots(gene_symbol);
CREATE INDEX IF NOT EXISTS idx_snapshots_sig
    ON clinvar_snapshots(clinical_significance);
CREATE INDEX IF NOT EXISTS idx_alerts_batch
    ON reclassification_alerts(batch_id);
