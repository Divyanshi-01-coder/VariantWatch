import sqlite3

conn = sqlite3.connect("variantwatch.db")
cursor = conn.cursor()

cursor.execute("""
INSERT OR IGNORE INTO variants
(variant_key, chromosome, position, reference_allele,
 alternate_allele, genome_assembly)
VALUES (?, ?, ?, ?, ?, ?)
""", (
    "GRCh38:17:43044295:C:T",
    "17",
    43044295,
    "C",
    "T",
    "GRCh38"
))

conn.commit()

cursor.execute("SELECT * FROM variants")
print(cursor.fetchall())

conn.close()