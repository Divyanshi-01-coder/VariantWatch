"""Zero-PHI VCF parser & synthetic test VCF generator (Person 1).

Privacy-by-design:
    - All '#' metadata/header lines and sample genotype columns (column 10+)
      are ignored completely.
    - Only anonymous genomic coordinates (CHROM, POS, REF, ALT) are extracted
      and normalized into ``GRCh38:{chrom}:{pos}:{ref}:{alt}`` keys.

Usage:
    # Build a 500-variant test VCF from 2021-01 VUS rows in clinvar_snapshots.csv
    python -m src.ingest.parse_vcf --make-test-vcf --snapshot 2021-01 --limit 500

    # Parse any VCF file and print extracted count + first 5 keys
    python -m src.ingest.parse_vcf --input data/processed/sample_2021_vus.vcf
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
from typing import Iterator, List, TextIO

import pandas as pd

from src.ingest.common import DEFAULT_ASSEMBLY, make_variant_key


def _open_text(file_path: Path) -> TextIO:
    """Open plain text .vcf or gzipped .vcf.gz safely."""
    if file_path.suffix.lower() == ".gz":
        return gzip.open(file_path, mode="rt", encoding="utf-8")
    return open(file_path, mode="r", encoding="utf-8")


def iter_vcf_variant_keys(
    file_path: Path,
    assembly: str = DEFAULT_ASSEMBLY,
) -> Iterator[str]:
    """Yield unique, normalized variant_keys from a VCF file (zero PHI retained).

    Handles:
      - Skips all metadata ('##') and column header ('#CHROM') lines.
      - Ignores FORMAT and sample genotype columns (strictly reads cols 0..4).
      - Splits multi-allelic ALT values (e.g. 'A,T') into separate keys.
      - Skips symbolic alleles like '<DEL>' or '*'.
    """
    seen = set()
    with _open_text(Path(file_path)) as fh:
        for line_num, raw_line in enumerate(fh, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) < 5:
                raise ValueError(
                    f"Malformed VCF row at line {line_num}: expected at least 5 tab-separated columns."
                )

            chrom, pos_str, _vid, ref, alt_field = parts[:5]
            if not pos_str.isdigit():
                continue

            for alt in alt_field.split(","):
                alt_clean = alt.strip()
                if not alt_clean or alt_clean in {".", "*"} or alt_clean.startswith("<"):
                    continue
                vkey = make_variant_key(chrom, int(pos_str), ref, alt_clean, assembly=assembly)
                if vkey not in seen:
                    seen.add(vkey)
                    yield vkey


def parse_vcf(file_path: Path | str, assembly: str = DEFAULT_ASSEMBLY) -> List[str]:
    """Return a list of unique normalized variant_keys from a VCF or VCF.gz file."""
    return list(iter_vcf_variant_keys(Path(file_path), assembly=assembly))


def create_test_vcf_from_snapshots(
    variants_csv: Path,
    snapshots_csv: Path,
    output_vcf: Path,
    snapshot_date: str = "2021-01",
    clinical_sig: str = "VUS",
    limit: int = 500,
) -> Path:
    """Create a realistic, completely anonymous VCF of VUS variants for testing.

    Person 2 can upload this file directly to FastAPI / Streamlit without using
    any real patient data.
    """
    variants_df = pd.read_csv(variants_csv, dtype=str)
    snapshots_df = pd.read_csv(snapshots_csv, dtype=str)

    filtered = snapshots_df[
        (snapshots_df["snapshot_date"] == snapshot_date)
        & (snapshots_df["clinical_sig"] == clinical_sig)
    ]
    merged = filtered.merge(variants_df, on="variant_key", how="inner")
    if merged.empty:
        raise ValueError(
            f"No rows found matching snapshot_date={snapshot_date!r} and clinical_sig={clinical_sig!r}."
        )

    sample = merged.head(limit).copy()
    sample["pos_int"] = sample["pos"].astype(int)
    sample = sample.sort_values(by=["chrom", "pos_int"])

    output_vcf.parent.mkdir(parents=True, exist_ok=True)
    with open(output_vcf, "w", encoding="utf-8") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##source=VariantWatch_SyntheticTest_{snapshot_date}_{clinical_sig}\n")
        fh.write("##INFO=<ID=GENE,Number=1,Type=String,Description=\"Gene symbol\">\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for row in sample.to_dict(orient="records"):
            vid = row.get("rs_id") if pd.notna(row.get("rs_id")) and row.get("rs_id") else "."
            gene = row.get("gene") if pd.notna(row.get("gene")) else "."
            fh.write(
                f"{row['chrom']}\t{row['pos_int']}\t{vid}\t{row['ref']}\t{row['alt']}\t.\tPASS\tGENE={gene}\n"
            )

    print(f"[done] Wrote {len(sample)} anonymous test variants to {output_vcf}")
    return output_vcf


def main() -> None:
    parser = argparse.ArgumentParser(description="Zero-PHI VCF parser & test generator.")
    parser.add_argument("--input", type=Path, help="Path to a .vcf or .vcf.gz file to parse.")
    parser.add_argument("--make-test-vcf", action="store_true")
    parser.add_argument("--variants-csv", type=Path, default=Path("data/processed/variants.csv"))
    parser.add_argument(
        "--snapshots-csv", type=Path, default=Path("data/processed/clinvar_snapshots.csv")
    )
    parser.add_argument(
        "--output-vcf", type=Path, default=Path("data/processed/sample_2021_vus.vcf")
    )
    parser.add_argument("--snapshot", default="2021-01")
    parser.add_argument("--limit", type=int, default=500)
    args = parser.parse_args()

    if args.make_test_vcf:
        create_test_vcf_from_snapshots(
            variants_csv=args.variants_csv,
            snapshots_csv=args.snapshots_csv,
            output_vcf=args.output_vcf,
            snapshot_date=args.snapshot,
            limit=args.limit,
        )
    elif args.input:
        keys = parse_vcf(args.input)
        print(f"Extracted {len(keys)} unique anonymous variant keys.")
        for k in keys[:5]:
            print("  ", k)
    else:
        parser.error("Provide either --input <file.vcf> or --make-test-vcf.")


if __name__ == "__main__":
    main()
