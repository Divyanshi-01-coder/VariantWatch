"""Historical ClinVar VUS reclassification backtest & chart generator (Person 1).

Compares every variant labeled 'VUS' in the baseline snapshot (e.g. 2021-01)
against a later snapshot (e.g. latest / 2026) and outputs:
  - benchmark/output/backtest_summary.json
  - benchmark/output/backtest_summary.md  (paste straight into README.md!)
  - benchmark/output/vus_outcomes.png
  - benchmark/output/top_genes_reclassified.png

Usage:
    python -m benchmark.run_backtest \
        --from-snapshot 2021-01 \
        --to-snapshot latest
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, Optional

import matplotlib

matplotlib.use("Agg")  # Safe headless backend (works without GUI/display)
import matplotlib.pyplot as plt
import pandas as pd

from src.rules.acmg_rules import evaluate_variant


def run_backtest_analysis(
    variants_csv: Path,
    snapshots_csv: Path,
    from_snapshot: str,
    to_snapshot: str,
    freq_csv: Optional[Path] = None,
) -> Dict[str, object]:
    """Compute real reclassification metrics between two ClinVar snapshots."""
    variants_df = pd.read_csv(variants_csv, dtype={"variant_key": str, "gene": str})
    snaps_df = pd.read_csv(snapshots_csv, dtype={"variant_key": str, "snapshot_date": str})

    old_vus = snaps_df[
        (snaps_df["snapshot_date"] == from_snapshot) & (snaps_df["clinical_sig"] == "VUS")
    ].copy()
    new_snap = snaps_df[snaps_df["snapshot_date"] == to_snapshot].copy()

    if old_vus.empty:
        raise ValueError(f"No VUS variants found in snapshot '{from_snapshot}'.")
    if new_snap.empty:
        raise ValueError(f"No rows found in snapshot '{to_snapshot}'.")

    merged = old_vus.merge(
        new_snap,
        on="variant_key",
        how="inner",
        suffixes=("_old", "_new"),
    ).merge(
        variants_df[["variant_key", "gene", "variation_id"]],
        on="variant_key",
        how="left",
    )

    freq_map: Dict[str, dict] = {}
    if freq_csv is not None and freq_csv.exists():
        freq_df = pd.read_csv(freq_csv, dtype={"variant_key": str})
        for row in freq_df.to_dict(orient="records"):
            freq_map[row["variant_key"]] = row

    alert_records = []
    for row in merged.to_dict(orient="records"):
        res = evaluate_variant(
            old_row={
                "clinical_sig": row["clinical_sig_old"],
                "snapshot_date": from_snapshot,
            },
            new_row={
                "clinical_sig": row["clinical_sig_new"],
                "snapshot_date": to_snapshot,
            },
            freq_row=freq_map.get(row["variant_key"]),
            variation_id=row.get("variation_id"),
        )
        alert_records.append(
            {
                "variant_key": row["variant_key"],
                "gene": row.get("gene") or "UNKNOWN",
                **res,
            }
        )

    results_df = pd.DataFrame(alert_records)
    total_tracked = len(results_df)
    outcome_counts = results_df["new_sig"].value_counts().to_dict()
    alert_counts = results_df["alert_type"].value_counts().to_dict()

    reclassified_mask = results_df["new_sig"] != "VUS"
    total_reclassified = int(reclassified_mask.sum())
    reclassified_pct = (
        round(100.0 * total_reclassified / total_tracked, 2) if total_tracked else 0.0
    )

    top_genes = (
        results_df[reclassified_mask]["gene"].value_counts().head(10).to_dict()
        if total_reclassified
        else {}
    )

    return {
        "from_snapshot": from_snapshot,
        "to_snapshot": to_snapshot,
        "total_baseline_vus_matched": total_tracked,
        "total_reclassified": total_reclassified,
        "reclassified_pct": reclassified_pct,
        "outcome_counts": outcome_counts,
        "alert_counts": alert_counts,
        "top_genes_reclassified": top_genes,
        "used_population_freq": bool(freq_map),
    }


def save_charts(summary: Dict[str, object], output_dir: Path) -> None:
    """Save 2 clean, README-ready matplotlib charts."""
    output_dir.mkdir(parents=True, exist_ok=True)
    from_s = summary["from_snapshot"]
    to_s = summary["to_snapshot"]

    # Chart 1: Outcome distribution of baseline VUS variants
    outcomes = summary["outcome_counts"]
    labels = list(outcomes.keys())
    values = list(outcomes.values())
    colors = {
        "VUS": "#6c757d",
        "Benign": "#2a9d8f",
        "Pathogenic": "#e63946",
        "Conflicting": "#f4a261",
    }
    bar_colors = [colors.get(lbl, "#457b9d") for lbl in labels]

    fig, ax = plt.subplots(figsize=(7, 4.5))
    bars = ax.bar(labels, values, color=bar_colors, edgecolor="#1d3557", linewidth=0.6)
    ax.set_title(f"Baseline VUS Outcomes ({from_s} → {to_s})", fontsize=12, fontweight="bold")
    ax.set_ylabel("Number of Variants")
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    for bar, val in zip(bars, values):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height(),
            f"{val:,}",
            ha="center",
            va="bottom",
            fontsize=9,
            fontweight="bold",
        )
    fig.tight_layout()
    fig.savefig(output_dir / "vus_outcomes.png", dpi=150)
    plt.close(fig)

    # Chart 2: Top genes with VUS reclassifications
    top_genes = summary["top_genes_reclassified"]
    if top_genes:
        genes = list(top_genes.keys())[::-1]
        counts = list(top_genes.values())[::-1]
        fig, ax = plt.subplots(figsize=(7, 4.5))
        bars = ax.barh(genes, counts, color="#457b9d", edgecolor="#1d3557", linewidth=0.6)
        ax.set_title(
            f"Top Genes With Reclassified VUS ({from_s} → {to_s})",
            fontsize=12,
            fontweight="bold",
        )
        ax.set_xlabel("Reclassified Variants")
        ax.grid(axis="x", linestyle="--", alpha=0.4)
        for bar, val in zip(bars, counts):
            ax.text(
                bar.get_width(),
                bar.get_y() + bar.get_height() / 2,
                f" {val:,}",
                va="center",
                fontsize=9,
            )
        fig.tight_layout()
        fig.savefig(output_dir / "top_genes_reclassified.png", dpi=150)
        plt.close(fig)


def write_markdown_report(summary: Dict[str, object], output_path: Path) -> None:
    """Write a copy-paste-ready Markdown benchmark table for README.md."""
    lines = [
        f"# Backtest Results ({summary['from_snapshot']} → {summary['to_snapshot']})",
        "",
        f"- **Matched baseline VUS variants:** {summary['total_baseline_vus_matched']:,}",
        f"- **Reclassified (no longer VUS):** {summary['total_reclassified']:,} ({summary['reclassified_pct']}%)",
        f"- **Population frequency file used:** {'Yes' if summary['used_population_freq'] else 'No'}",
        "",
        "## Outcome Breakdown",
        "| New Classification | Count |",
        "| :--- | ---: |",
    ]
    for label, count in summary["outcome_counts"].items():
        lines.append(f"| {label} | {count:,} |")

    lines.extend(["", "## Alert Types", "| Alert Type | Count |", "| :--- | ---: |"])
    for label, count in summary["alert_counts"].items():
        lines.append(f"| {label} | {count:,} |")

    if summary["top_genes_reclassified"]:
        lines.extend(["", "## Top Genes With Reclassifications", "| Gene | Reclassified |", "| :--- | ---: |"])
        for gene, count in summary["top_genes_reclassified"].items():
            lines.append(f"| {gene} | {count:,} |")

    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Run ClinVar historical VUS backtest.")
    parser.add_argument("--variants-csv", type=Path, default=Path("data/processed/variants.csv"))
    parser.add_argument(
        "--snapshots-csv", type=Path, default=Path("data/processed/clinvar_snapshots.csv")
    )
    parser.add_argument("--freq-csv", type=Path, default=Path("data/processed/population_freq.csv"))
    parser.add_argument("--from-snapshot", default="2021-01")
    parser.add_argument("--to-snapshot", default="latest")
    parser.add_argument("--output-dir", type=Path, default=Path("benchmark/output"))
    args = parser.parse_args()

    summary = run_backtest_analysis(
        variants_csv=args.variants_csv,
        snapshots_csv=args.snapshots_csv,
        from_snapshot=args.from_snapshot,
        to_snapshot=args.to_snapshot,
        freq_csv=args.freq_csv,
    )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "backtest_summary.json"
    md_path = args.output_dir / "backtest_summary.md"
    json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    write_markdown_report(summary, md_path)
    save_charts(summary, args.output_dir)

    print(f"[done] Matched {summary['total_baseline_vus_matched']:,} baseline VUS variants")
    print(
        f"[done] Reclassified: {summary['total_reclassified']:,} ({summary['reclassified_pct']}%)"
    )
    print(f"[done] Saved report & charts to {args.output_dir}")


if __name__ == "__main__":
    main()
