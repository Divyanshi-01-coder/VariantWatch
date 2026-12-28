"""Download, filter, and normalize NCBI ClinVar monthly snapshots.

Outputs two clean CSVs ready for Person 2's SQL tables:
  1. data/processed/variants.csv
     Columns: variant_key, chrom, pos, ref, alt, gene, variation_id, rs_id
  2. data/processed/clinvar_snapshots.csv
     Columns: variant_key, snapshot_date, clinical_sig, review_status,
              last_evaluated, phenotype_list

Usage (PowerShell / Terminal):
    # Download 3 snapshots (2021-01, 2024-01, latest) and process them
    python -m src.ingest.fetch_clinvar --snapshots 2021-01 2024-01 latest

    # Re-process already downloaded files offline
    python -m src.ingest.fetch_clinvar --snapshots 2021-01 2024-01 latest --skip-download
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
from typing import Iterable, List, Optional, Set, TextIO, Tuple

import pandas as pd

from src.ingest.common import (
    DEFAULT_ASSEMBLY,
    DEFAULT_GENE_PANEL,
    make_variant_key,
    normalize_chrom,
    standardize_clinical_sig,
)

CLINVAR_LATEST_URL = (
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
)
CLINVAR_ARCHIVE_URL_TEMPLATE = (
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/"
    "variant_summary_{snapshot}.txt.gz"
)
CLINVAR_ARCHIVE_YEAR_URL_TEMPLATE = (
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/"
    "{year}/variant_summary_{snapshot}.txt.gz"
)

INVALID_VALUES = {"", "-", "na", "n/a", "-1", "nan", "none"}

# Review status ranking used to pick the best row if duplicates appear
REVIEW_PRIORITY = {
    "practice guideline": 5,
    "reviewed by expert panel": 4,
    "criteria provided, multiple submitters, no conflicts": 3,
    "criteria provided, single submitter": 2,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, conflicting interpretations": 1,
}


def _candidate_urls(snapshot: str) -> List[str]:
    """Return candidate NCBI ClinVar URLs (checks yearly archive folder too)."""
    if snapshot == "latest":
        return [CLINVAR_LATEST_URL]
    urls = [CLINVAR_ARCHIVE_URL_TEMPLATE.format(snapshot=snapshot)]
    if "-" in snapshot:
        year = snapshot.split("-", 1)[0]
        if year.isdigit():
            # Older years (e.g. 2021-2024) live inside archive/{year}/
            urls.insert(
                0,
                CLINVAR_ARCHIVE_YEAR_URL_TEMPLATE.format(year=year, snapshot=snapshot),
            )
    return urls


def download_snapshot(snapshot: str, raw_dir: Path, timeout: int = 120) -> Path:
    """Stream-download a ClinVar variant_summary .txt.gz file into raw_dir.

    Skips downloading if the file already exists locally (saves bandwidth/time).
    """
    import requests

    raw_dir.mkdir(parents=True, exist_ok=True)
    dest = (
        raw_dir / "variant_summary_latest.txt.gz"
        if snapshot == "latest"
        else raw_dir / f"variant_summary_{snapshot}.txt.gz"
    )
    if dest.exists() and dest.stat().st_size > 0:
        size_mb = dest.stat().st_size / (1024 * 1024)
        print(f"[cached]   Reusing {dest} ({size_mb:.1f} MB)")
        return dest

    last_error: Optional[Exception] = None
    for url in _candidate_urls(snapshot):
        print(f"[download] {snapshot} -> {url}")
        try:
            with requests.get(url, stream=True, timeout=timeout) as resp:
                if resp.status_code == 404:
                    continue
                resp.raise_for_status()
                with open(dest, "wb") as f:
                    for chunk in resp.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            f.write(chunk)
            size_mb = dest.stat().st_size / (1024 * 1024)
            print(f"[saved]    {dest} ({size_mb:.1f} MB)")
            return dest
        except requests.RequestException as exc:
            last_error = exc
            if dest.exists():
                dest.unlink()

    if last_error is not None:
        raise last_error
    raise FileNotFoundError(
        f"ClinVar snapshot '{snapshot}' not found at any URL: {_candidate_urls(snapshot)}"
    )


def _review_rank(status: str) -> int:
    return REVIEW_PRIORITY.get(str(status).strip().lower(), 0)


def _open_clinvar(file_path: Path) -> TextIO:
    """Open .txt.gz or plain .txt ClinVar TSV cleanly."""
    if file_path.suffix.lower() == ".gz":
        return gzip.open(file_path, mode="rt", encoding="utf-8", errors="replace")
    return open(file_path, mode="r", encoding="utf-8", errors="replace")


def _clean_field(text: str) -> str:
    val = text.strip()
    return "" if val.lower() in INVALID_VALUES else val


def process_clinvar_file(
    file_path: Path,
    snapshot_date: str,
    gene_panel: Optional[Set[str]] = None,
    assembly: str = DEFAULT_ASSEMBLY,
    chunksize: int = 100_000,  # kept for backward signature compatibility
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Stream-filter one ClinVar variant_summary TSV (.txt.gz or .txt) fast.

    Uses pure Python streaming instead of pandas apply() so a 440+ MB ClinVar
    file finishes in seconds with minimal RAM.

    Returns:
        (variants_df, snapshots_df)
    """
    del chunksize  # unused with streaming reader
    panel = {g.upper() for g in (gene_panel or DEFAULT_GENE_PANEL)}
    variant_rows: List[dict] = []
    snapshot_rows: List[dict] = []

    with _open_clinvar(Path(file_path)) as fh:
        header_line = fh.readline()
        if not header_line:
            return (
                pd.DataFrame(
                    columns=[
                        "variant_key",
                        "chrom",
                        "pos",
                        "ref",
                        "alt",
                        "gene",
                        "variation_id",
                        "rs_id",
                    ]
                ),
                pd.DataFrame(
                    columns=[
                        "variant_key",
                        "snapshot_date",
                        "clinical_sig",
                        "review_status",
                        "last_evaluated",
                        "phenotype_list",
                    ]
                ),
            )

        headers = [h.strip() for h in header_line.rstrip("\r\n").split("\t")]
        idx = {name: i for i, name in enumerate(headers)}

        i_assembly = idx["Assembly"]
        i_gene = idx["GeneSymbol"]
        i_sig = idx["ClinicalSignificance"]
        i_chrom = idx["Chromosome"]
        i_review = idx.get("ReviewStatus")
        i_eval = idx.get("LastEvaluated")
        i_pheno = idx.get("PhenotypeList")
        i_varid = idx.get("VariationID")
        i_rs = idx.get("RS# (dbSNP)")

        if {"PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF"}.issubset(idx):
            i_pos = idx["PositionVCF"]
            i_ref = idx["ReferenceAlleleVCF"]
            i_alt = idx["AlternateAlleleVCF"]
        else:
            i_pos = idx["Start"]
            i_ref = idx["ReferenceAllele"]
            i_alt = idx["AlternateAllele"]

        max_req_idx = max(i_assembly, i_gene, i_sig, i_chrom, i_pos, i_ref, i_alt)

        for raw_line in fh:
            cols = raw_line.rstrip("\r\n").split("\t")
            if len(cols) <= max_req_idx:
                continue

            # 1. Fast genome build check
            if cols[i_assembly] != assembly:
                continue

            # 2. Fast gene panel check (handles single gene in O(1) before split)
            gs_raw = cols[i_gene]
            if not gs_raw:
                continue
            gs_upper = gs_raw.upper()
            if gs_upper in panel:
                gene = gs_upper
            elif ";" in gs_upper:
                gene = next((g.strip() for g in gs_upper.split(";") if g.strip() in panel), "")
                if not gene:
                    continue
            else:
                continue

            # 3. Clean coordinates & alleles
            chrom = _clean_field(cols[i_chrom])
            pos = _clean_field(cols[i_pos])
            ref = _clean_field(cols[i_ref])
            alt = _clean_field(cols[i_alt])
            if not (chrom and pos and ref and alt):
                continue
            if not pos.isdigit() or ref.startswith("<") or alt.startswith("<"):
                continue

            clinical_sig = standardize_clinical_sig(cols[i_sig])
            if clinical_sig == "Other":
                continue

            try:
                vkey = make_variant_key(chrom, int(pos), ref, alt, assembly=assembly)
            except ValueError:
                continue

            var_id_raw = _clean_field(cols[i_varid]) if i_varid is not None and i_varid < len(cols) else ""
            variation_id = int(var_id_raw) if var_id_raw.isdigit() else None

            rs_raw = _clean_field(cols[i_rs]) if i_rs is not None and i_rs < len(cols) else ""
            rs_id = f"rs{rs_raw}" if rs_raw and rs_raw.isdigit() else rs_raw

            review_status = (
                _clean_field(cols[i_review]) if i_review is not None and i_review < len(cols) else ""
            )
            last_evaluated = (
                _clean_field(cols[i_eval]) if i_eval is not None and i_eval < len(cols) else ""
            )
            phenotype_list = (
                _clean_field(cols[i_pheno]) if i_pheno is not None and i_pheno < len(cols) else ""
            )

            variant_rows.append(
                {
                    "variant_key": vkey,
                    "chrom": normalize_chrom(chrom),
                    "pos": int(pos),
                    "ref": ref.upper(),
                    "alt": alt.upper(),
                    "gene": gene,
                    "variation_id": variation_id,
                    "rs_id": rs_id,
                }
            )
            snapshot_rows.append(
                {
                    "variant_key": vkey,
                    "snapshot_date": snapshot_date,
                    "clinical_sig": clinical_sig,
                    "review_status": review_status,
                    "last_evaluated": last_evaluated,
                    "phenotype_list": phenotype_list,
                    "_rank": _review_rank(review_status),
                }
            )

    variants_df = pd.DataFrame(
        variant_rows,
        columns=["variant_key", "chrom", "pos", "ref", "alt", "gene", "variation_id", "rs_id"],
    )
    if not variants_df.empty:
        variants_df = variants_df.drop_duplicates(subset=["variant_key"], keep="first")

    snapshots_df = pd.DataFrame(
        snapshot_rows,
        columns=[
            "variant_key",
            "snapshot_date",
            "clinical_sig",
            "review_status",
            "last_evaluated",
            "phenotype_list",
            "_rank",
        ],
    )
    if not snapshots_df.empty:
        snapshots_df = (
            snapshots_df.sort_values(by=["_rank", "last_evaluated"], ascending=[False, False])
            .drop_duplicates(subset=["variant_key", "snapshot_date"], keep="first")
            .drop(columns=["_rank"])
            .reset_index(drop=True)
        )
    else:
        snapshots_df = snapshots_df.drop(columns=["_rank"])

    return variants_df, snapshots_df


def build_combined_csvs(
    snapshot_files: Iterable[Tuple[str, Path]],
    processed_dir: Path,
    gene_panel: Optional[Set[str]] = None,
) -> Tuple[Path, Path]:
    """Process multiple ClinVar snapshots and save combined variants.csv & clinvar_snapshots.csv."""
    processed_dir.mkdir(parents=True, exist_ok=True)
    all_variants: List[pd.DataFrame] = []
    all_snapshots: List[pd.DataFrame] = []

    for snap_date, path in snapshot_files:
        print(f"[process]  {snap_date} from {path}")
        v_df, s_df = process_clinvar_file(path, snapshot_date=snap_date, gene_panel=gene_panel)
        print(f"           -> {len(v_df):,} unique variants, {len(s_df):,} snapshot rows")
        all_variants.append(v_df)
        all_snapshots.append(s_df)

    combined_variants = (
        pd.concat(all_variants, ignore_index=True)
        .drop_duplicates(subset=["variant_key"], keep="last")
        .sort_values(by=["chrom", "pos", "ref", "alt"])
        .reset_index(drop=True)
    )
    combined_snapshots = (
        pd.concat(all_snapshots, ignore_index=True)
        .drop_duplicates(subset=["variant_key", "snapshot_date"], keep="last")
        .sort_values(by=["variant_key", "snapshot_date"])
        .reset_index(drop=True)
    )

    variants_out = processed_dir / "variants.csv"
    snapshots_out = processed_dir / "clinvar_snapshots.csv"
    combined_variants.to_csv(variants_out, index=False)
    combined_snapshots.to_csv(snapshots_out, index=False)

    print(f"[done]     Saved {variants_out} ({len(combined_variants):,} rows)")
    print(f"[done]     Saved {snapshots_out} ({len(combined_snapshots):,} rows)")
    return variants_out, snapshots_out


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch & normalize ClinVar snapshots.")
    parser.add_argument(
        "--snapshots",
        nargs="+",
        default=["2021-01", "2024-01", "latest"],
        help="List of YYYY-MM archive tags and/or 'latest'.",
    )
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--processed-dir", type=Path, default=Path("data/processed"))
    parser.add_argument("--skip-download", action="store_true")
    parser.add_argument(
        "--delete-raw",
        action="store_true",
        help="Delete raw .txt.gz files right after extracting clean CSVs (saves disk space).",
    )
    parser.add_argument(
        "--genes",
        nargs="*",
        default=None,
        help="Optional custom gene list (defaults to 20-gene clinical panel).",
    )
    args = parser.parse_args()

    snapshot_files: List[Tuple[str, Path]] = []
    for snap in args.snapshots:
        local_path = args.raw_dir / f"variant_summary_{snap}.txt.gz"
        if not args.skip_download:
            local_path = download_snapshot(snap, args.raw_dir)
        elif not local_path.exists():
            raise FileNotFoundError(
                f"Expected {local_path} when --skip-download is set. Run without --skip-download first."
            )
        snapshot_files.append((snap, local_path))

    gene_panel = {g.upper() for g in args.genes} if args.genes else DEFAULT_GENE_PANEL
    build_combined_csvs(snapshot_files, args.processed_dir, gene_panel=gene_panel)

    if args.delete_raw:
        for _, path in snapshot_files:
            if path.exists():
                path.unlink()
                print(f"[cleanup]  Deleted raw file {path}")


if __name__ == "__main__":
    main()
