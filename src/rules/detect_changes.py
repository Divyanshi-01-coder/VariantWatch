import sqlite3
import csv
import os
from collections import defaultdict
from src.rules.classification_utils import normalize, meaningful

DB_FILE = "variantwatch_v2.db"
OUTPUT_FILE = "data/processed/classification_changes.csv"

conn = sqlite3.connect(DB_FILE)

rows = conn.execute("""
    SELECT
        v.variant_key,
        s.clinvar_variation_id,
        s.snapshot_date,
        s.gene_symbol,
        s.clinical_significance,
        s.review_status
    FROM variants v
    JOIN clinvar_snapshots s
    ON v.variant_id = s.variant_id
    ORDER BY v.variant_key, s.clinvar_variation_id, s.snapshot_date
""").fetchall()

conn.close()

data = defaultdict(lambda: defaultdict(
    lambda: {"genes": set(), "classes": set(), "reviews": set()}
))

for key, variation_id, date, gene, classification, review in rows:
    group = (key, variation_id)
    item = data[group][date]

    if gene:
        item["genes"].add(gene)
    if classification:
        item["classes"].add(classification.strip())
    if review:
        item["reviews"].add(review.strip())



changes = []

for (key, variation_id), snapshots in data.items():
    dates = sorted(snapshots)

    for old_date, new_date in zip(dates, dates[1:]):
        old = snapshots[old_date]
        new = snapshots[new_date]

        old_classes = meaningful(old["classes"])
        new_classes = meaningful(new["classes"])

        if not old_classes or not new_classes:
            continue

        if {normalize(x) for x in old_classes} != {
            normalize(x) for x in new_classes
        }:
            changes.append({
                "variant_key": key,
                "variation_id": variation_id,
                "gene_symbol": "; ".join(sorted(old["genes"] | new["genes"])),
                "old_snapshot": old_date,
                "new_snapshot": new_date,
                "old_classification": "; ".join(sorted(old_classes)),
                "new_classification": "; ".join(sorted(new_classes)),
                "old_review_status": "; ".join(sorted(old["reviews"])),
                "new_review_status": "; ".join(sorted(new["reviews"]))
            })

os.makedirs("data/processed", exist_ok=True)

fields = [
    "variant_key", "variation_id", "gene_symbol",
    "old_snapshot", "new_snapshot",
    "old_classification", "new_classification",
    "old_review_status", "new_review_status"
]

with open(OUTPUT_FILE, "w", newline="", encoding="utf-8") as file:
    writer = csv.DictWriter(file, fieldnames=fields)
    writer.writeheader()
    writer.writerows(changes)

print("Corrected VariantWatch detection completed!")
print("Variant-VariationID pairs checked:", len(data))
print("Potential classification changes:", len(changes))
print("Report:", OUTPUT_FILE)

for change in changes[:10]:
    print(
        change["gene_symbol"],
        change["variation_id"],
        change["old_snapshot"], "->", change["new_snapshot"],
        change["old_classification"], "->",
        change["new_classification"]
    )
