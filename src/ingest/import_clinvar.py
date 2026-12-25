
import gzip
import sqlite3
import csv

DATA_FILE = "data/processed/selected_variants.tsv.gz"
DB_FILE = "variantwatch_v2.db"

conn = sqlite3.connect(DB_FILE)
conn.execute("PRAGMA foreign_keys = ON")
cursor = conn.cursor()

inserted_variants = 0
inserted_snapshots = 0
skipped_records = 0

with gzip.open(DATA_FILE, "rt", encoding="utf-8") as file:
    reader = csv.DictReader(file, delimiter="\t")

    for row in reader:
        position = row["PositionVCF"]
        ref = row["ReferenceAlleleVCF"]
        alt = row["AlternateAlleleVCF"]
        assembly = row["Assembly"]
        chromosome = row["Chromosome"]

        # Invalid or missing coordinates are not used as variant keys.
        valid = (
            position.isdigit()
            and int(position) > 0
            and ref not in ("", "na", "-")
            and alt not in ("", "na", "-")
        )

        if not valid:
            skipped_records += 1
            continue

        variant_key = (
            f"{assembly}:{chromosome}:{int(position)}:"
            f"{ref.upper()}:{alt.upper()}"
        )

        cursor.execute("""
            INSERT OR IGNORE INTO variants
            (variant_key, chromosome, position,
             reference_allele, alternate_allele, genome_assembly)
            VALUES (?, ?, ?, ?, ?, ?)
        """, (
            variant_key, chromosome, int(position),
            ref.upper(), alt.upper(), assembly
        ))

        inserted_variants += cursor.rowcount

        cursor.execute(
            "SELECT variant_id FROM variants WHERE variant_key = ?",
            (variant_key,)
        )
        variant_id = cursor.fetchone()[0]

        cursor.execute("""
            INSERT OR IGNORE INTO clinvar_snapshots
            (variant_id, snapshot_date, clinvar_variation_id,
             gene_symbol, clinical_significance, review_status,
             condition_name, phenotype_list, last_evaluated,
             somatic_clinical_impact, oncogenicity)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, (
            variant_id,
            "2026-12-25",
            row["VariationID"],
            row["GeneSymbol"],
            row["ClinicalSignificance"],
            row["ReviewStatus"],
            row["PhenotypeList"],
            row["PhenotypeList"],
            row["LastEvaluated"],
            row["SomaticClinicalImpact"],
            row["Oncogenicity"]
        ))

        inserted_snapshots += cursor.rowcount

conn.commit()
conn.close()

print("ClinVar import completed!")
print("New variants:", inserted_variants)
print("New snapshots:", inserted_snapshots)
print("Skipped invalid records:", skipped_records)
