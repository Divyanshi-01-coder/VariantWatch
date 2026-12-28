"""Shared constants and normalization helpers for VariantWatch (Person 1).

Both Person 1 (Python/data) and Person 2 (SQL/backend) rely on the exact
same ``variant_key`` format:
    GRCh38:{chrom}:{pos}:{ref}:{alt}
where ``chrom`` has no "chr" prefix and ``ref``/``alt`` are uppercase.
"""

from __future__ import annotations

from typing import Set

DEFAULT_ASSEMBLY = "GRCh38"

# Focused 20-gene clinical panel (cancer, cardiac, metabolic, recessive)
# Keeps downloads/CSVs fast on a normal laptop for Version 1.
DEFAULT_GENE_PANEL: Set[str] = {
    "BRCA1",
    "BRCA2",
    "TP53",
    "MLH1",
    "MSH2",
    "MSH6",
    "PMS2",
    "PTEN",
    "APC",
    "MUTYH",
    "MYBPC3",
    "MYH7",
    "LDLR",
    "SCN5A",
    "CFTR",
    "RB1",
    "VHL",
    "RET",
    "ATM",
    "PALB2",
}


def normalize_chrom(chrom: str) -> str:
    """Strip 'chr' prefix (case-insensitive) and standardize MT."""
    c = str(chrom).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    c = c.upper()
    if c == "M":
        c = "MT"
    return c


def make_variant_key(
    chrom: str,
    pos: int | str,
    ref: str,
    alt: str,
    assembly: str = DEFAULT_ASSEMBLY,
) -> str:
    """Build the canonical VariantWatch primary key.

    Example:
        make_variant_key("chr17", 43094464, "g", "a")
        -> "GRCh38:17:43094464:G:A"
    """
    norm_chrom = normalize_chrom(chrom)
    norm_pos = int(str(pos).strip())
    norm_ref = str(ref).strip().upper()
    norm_alt = str(alt).strip().upper()
    if not norm_chrom or not norm_ref or not norm_alt or norm_pos <= 0:
        raise ValueError(
            f"Invalid variant fields: chrom={chrom!r}, pos={pos!r}, ref={ref!r}, alt={alt!r}"
        )
    return f"{assembly}:{norm_chrom}:{norm_pos}:{norm_ref}:{norm_alt}"


def standardize_clinical_sig(raw_sig: str) -> str:
    """Map messy ClinVar ClinicalSignificance text into 4 clean buckets.

    Returns one of:
        'Pathogenic', 'Benign', 'VUS', 'Conflicting', or 'Other'
    """
    if raw_sig is None:
        return "Other"
    text = str(raw_sig).strip().lower()
    if not text or text in {"-", "na", "not provided", "no classification for the single variant"}:
        return "Other"

    # Check conflicting first because the text often also contains "pathogenic"/"benign"
    if "conflicting" in text:
        return "Conflicting"

    has_pathogenic = "pathogenic" in text
    has_benign = "benign" in text
    has_vus = "uncertain significance" in text

    if has_pathogenic and has_benign:
        return "Conflicting"
    if has_pathogenic:
        return "Pathogenic"
    if has_benign:
        return "Benign"
    if has_vus:
        return "VUS"
    return "Other"
