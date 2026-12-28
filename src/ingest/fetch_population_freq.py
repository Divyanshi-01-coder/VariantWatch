"""Fetch real GRCh38 Global & South Asian (SAS) allele frequencies from gnomAD v4.

Uses the official public gnomAD GraphQL API (NO giant VCF downloads — zero
storage bloat!). Computes combined exome + genome allele frequencies:
    AF = (AC_exome + AC_genome) / (AN_exome + AN_genome)

Outputs:
    data/processed/population_freq.csv
    Columns: variant_key, af_global, af_sas, source

Usage (PowerShell):
    # Fetch real gnomAD v4 frequencies for your 500-variant test VCF
    python -m src.ingest.fetch_population_freq --vcf data/processed/sample_2021_vus.vcf

    # Or fetch for up to 200 reclassified variants from clinvar_snapshots.csv
    python -m src.ingest.fetch_population_freq --limit 200
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import pandas as pd

from src.ingest.parse_vcf import parse_vcf

GNOMAD_API_URL = "https://gnomad.broadinstitute.org/api"

VARIANT_QUERY = """
query GetVariantPopulations($variantId: String!, $datasetId: DatasetId!) {
  variant(variantId: $variantId, dataset: $datasetId) {
    variant_id
    exome {
      ac
      an
      populations {
        id
        ac
        an
      }
    }
    genome {
      ac
      an
      populations {
        id
        ac
        an
      }
    }
  }
}
"""


def variant_key_to_gnomad_id(variant_key: str) -> str:
    """Convert 'GRCh38:17:43094464:G:A' -> '17-43094464-G-A'."""
    parts = variant_key.split(":")
    if len(parts) != 5:
        raise ValueError(f"Expected 'ASSEMBLY:CHROM:POS:REF:ALT', got {variant_key!r}")
    _assembly, chrom, pos, ref, alt = parts
    return f"{chrom}-{pos}-{ref}-{alt}"


def extract_combined_af(variant_payload: Optional[dict]) -> Optional[Tuple[float, float]]:
    """Compute (af_global, af_sas) by combining exome + genome AC/AN counts."""
    if not variant_payload:
        return None

    global_ac = 0
    global_an = 0
    sas_ac = 0
    sas_an = 0

    for assay in ("exome", "genome"):
        block = variant_payload.get(assay)
        if not block:
            continue
        global_ac += int(block.get("ac") or 0)
        global_an += int(block.get("an") or 0)
        for pop in block.get("populations") or []:
            if pop.get("id") == "sas":
                sas_ac += int(pop.get("ac") or 0)
                sas_an += int(pop.get("an") or 0)
                break

    if global_an == 0:
        return None

    af_global = global_ac / global_an
    af_sas = (sas_ac / sas_an) if sas_an > 0 else 0.0
    return round(af_global, 8), round(af_sas, 8)


def fetch_single_variant(
    variant_key: str,
    session: object,
    dataset_id: str = "gnomad_r4",
    timeout: int = 20,
    max_retries: int = 3,
) -> Optional[Dict[str, object]]:
    """Query gnomAD GraphQL API for one variant with gentle retries."""
    gnomad_id = variant_key_to_gnomad_id(variant_key)
    for attempt in range(max_retries):
        try:
            resp = session.post(
                GNOMAD_API_URL,
                json={
                    "query": VARIANT_QUERY,
                    "variables": {"variantId": gnomad_id, "datasetId": dataset_id},
                },
                timeout=timeout,
            )
            if resp.status_code == 429 or resp.status_code >= 500:
                time.sleep(1.5 * (attempt + 1))
                continue
            resp.raise_for_status()
            payload = resp.json()
            if payload.get("errors"):
                # Print non-"not found" schema/query errors clearly so bugs aren't silent
                first_msg = str(payload["errors"][0].get("message", ""))
                if "not found" not in first_msg.lower():
                    print(f"[warn]   gnomAD API error for {gnomad_id}: {first_msg}")
                return None
            variant_data = (payload.get("data") or {}).get("variant")
            freqs = extract_combined_af(variant_data)
            if freqs is None:
                return None
            af_global, af_sas = freqs
            return {
                "variant_key": variant_key,
                "af_global": af_global,
                "af_sas": af_sas,
                "source": dataset_id,
            }
        except Exception:
            if attempt + 1 == max_retries:
                return None
            time.sleep(1.0 * (attempt + 1))
    return None


def fetch_population_frequencies(
    variant_keys: Iterable[str],
    output_csv: Path,
    delay_sec: float = 0.25,
    dataset_id: str = "gnomad_r4",
) -> Path:
    """Fetch frequencies for a list of variant_keys and write population_freq.csv."""
    import requests

    keys = list(dict.fromkeys(variant_keys))
    rows: List[Dict[str, object]] = []
    session = requests.Session()
    session.headers.update({"User-Agent": "VariantWatch-StudentResearch/1.0"})

    print(f"[gnomad] Querying {len(keys)} variants against {dataset_id}...")
    for i, vkey in enumerate(keys, start=1):
        rec = fetch_single_variant(vkey, session=session, dataset_id=dataset_id)
        if rec is not None:
            rows.append(rec)
        if i % 25 == 0 or i == len(keys):
            print(f"         Progress: {i}/{len(keys)} queried | {len(rows)} found in gnomAD")
        if delay_sec > 0 and i < len(keys):
            time.sleep(delay_sec)

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows, columns=["variant_key", "af_global", "af_sas", "source"])
    df.to_csv(output_csv, index=False)
    print(f"[done]   Saved {output_csv} ({len(df)} variants with real gnomAD v4 frequencies)")
    return output_csv


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Fetch Global & South Asian (SAS) allele frequencies from gnomAD v4."
    )
    parser.add_argument("--vcf", type=Path, default=Path("data/processed/sample_2021_vus.vcf"))
    parser.add_argument(
        "--output-csv", type=Path, default=Path("data/processed/population_freq.csv")
    )
    parser.add_argument("--limit", type=int, default=200, help="Max variants to query.")
    parser.add_argument("--delay", type=float, default=0.25, help="Pause between API requests.")
    args = parser.parse_args()

    if not args.vcf.exists():
        raise FileNotFoundError(
            f"{args.vcf} not found. Run: python -m src.ingest.parse_vcf --make-test-vcf"
        )
    keys = parse_vcf(args.vcf)[: args.limit]
    fetch_population_frequencies(keys, output_csv=args.output_csv, delay_sec=args.delay)


if __name__ == "__main__":
    main()
