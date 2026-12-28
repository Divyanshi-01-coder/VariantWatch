"""Unit tests for all Person 1 modules (ingest, VCF parser, rules, backtest)."""

from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd
import pytest

from benchmark.run_backtest import run_backtest_analysis, save_charts, write_markdown_report
from src.ingest.common import make_variant_key, normalize_chrom, standardize_clinical_sig
from src.ingest.fetch_clinvar import build_combined_csvs, process_clinvar_file
from src.ingest.fetch_population_freq import extract_combined_af, variant_key_to_gnomad_id
from src.ingest.parse_vcf import create_test_vcf_from_snapshots, parse_vcf
from src.rules.acmg_rules import build_clinvar_url, evaluate_variant


def test_normalize_chrom_and_variant_key() -> None:
    assert normalize_chrom("chr17") == "17"
    assert normalize_chrom("ChrX") == "X"
    assert normalize_chrom("chrM") == "MT"
    assert make_variant_key("chr17", "43094464", "g", "a") == "GRCh38:17:43094464:G:A"


def test_make_variant_key_rejects_bad_values() -> None:
    with pytest.raises(ValueError):
        make_variant_key("17", 0, "G", "A")
    with pytest.raises(ValueError):
        make_variant_key("17", 100, "", "A")


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        ("Pathogenic", "Pathogenic"),
        ("Likely pathogenic", "Pathogenic"),
        ("Benign/Likely benign", "Benign"),
        ("Uncertain significance", "VUS"),
        ("Conflicting classifications of pathogenicity", "Conflicting"),
        ("Conflicting interpretations of pathogenicity", "Conflicting"),
        ("not provided", "Other"),
        ("", "Other"),
    ],
)
def test_standardize_clinical_sig(raw: str, expected: str) -> None:
    assert standardize_clinical_sig(raw) == expected


def test_process_clinvar_file_filters_and_deduplicates(tmp_path: Path) -> None:
    sample_tsv = tmp_path / "variant_summary_2021-01.txt"
    rows = [
        {
            "GeneSymbol": "BRCA1",
            "ClinicalSignificance": "Uncertain significance",
            "ReviewStatus": "criteria provided, single submitter",
            "LastEvaluated": "2020-05-01",
            "PhenotypeList": "Hereditary breast cancer",
            "Assembly": "GRCh38",
            "Chromosome": "17",
            "VariationID": "1001",
            "RS# (dbSNP)": "80357906",
            "PositionVCF": "43094464",
            "ReferenceAlleleVCF": "g",
            "AlternateAlleleVCF": "a",
        },
        # Duplicate with HIGHER review status -> must win
        {
            "GeneSymbol": "BRCA1",
            "ClinicalSignificance": "Pathogenic",
            "ReviewStatus": "reviewed by expert panel",
            "LastEvaluated": "2020-09-01",
            "PhenotypeList": "Hereditary breast cancer",
            "Assembly": "GRCh38",
            "Chromosome": "17",
            "VariationID": "1001",
            "RS# (dbSNP)": "80357906",
            "PositionVCF": "43094464",
            "ReferenceAlleleVCF": "G",
            "AlternateAlleleVCF": "A",
        },
        # Wrong genome build -> must be filtered out
        {
            "GeneSymbol": "BRCA1",
            "ClinicalSignificance": "Pathogenic",
            "ReviewStatus": "reviewed by expert panel",
            "LastEvaluated": "2020-09-01",
            "PhenotypeList": "Hereditary breast cancer",
            "Assembly": "GRCh37",
            "Chromosome": "17",
            "VariationID": "1002",
            "RS# (dbSNP)": "111",
            "PositionVCF": "41245464",
            "ReferenceAlleleVCF": "G",
            "AlternateAlleleVCF": "A",
        },
        # Gene NOT in panel -> must be filtered out
        {
            "GeneSymbol": "FAKEGENE",
            "ClinicalSignificance": "Pathogenic",
            "ReviewStatus": "criteria provided, single submitter",
            "LastEvaluated": "2020-09-01",
            "PhenotypeList": "None",
            "Assembly": "GRCh38",
            "Chromosome": "1",
            "VariationID": "1003",
            "RS# (dbSNP)": "222",
            "PositionVCF": "12345",
            "ReferenceAlleleVCF": "C",
            "AlternateAlleleVCF": "T",
        },
    ]
    pd.DataFrame(rows).to_csv(sample_tsv, sep="\t", index=False)

    variants_df, snapshots_df = process_clinvar_file(
        sample_tsv, snapshot_date="2021-01", gene_panel={"BRCA1"}
    )
    assert len(variants_df) == 1
    assert len(snapshots_df) == 1
    assert variants_df.iloc[0]["variant_key"] == "GRCh38:17:43094464:G:A"
    assert variants_df.iloc[0]["rs_id"] == "rs80357906"
    assert snapshots_df.iloc[0]["clinical_sig"] == "Pathogenic"


def test_parse_vcf_splits_multiallelic_and_strips_phi(tmp_path: Path) -> None:
    vcf_gz = tmp_path / "patient_secret_name.vcf.gz"
    content = "\n".join(
        [
            "##fileformat=VCFv4.2",
            "##patient=DO_NOT_KEEP_THIS_NAME",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_RAHUL",
            "chr17\t43094464\t.\tg\ta,t\t99\tPASS\t.\tGT\t0/1",
            "chr13\t32338410\t.\tC\t<DEL>,*\t50\tPASS\t.\tGT\t1/1",
            "17\t43094464\t.\tG\tA\t99\tPASS\t.\tGT\t0/1",  # duplicate after norm
        ]
    ) + "\n"
    with gzip.open(vcf_gz, "wt", encoding="utf-8") as fh:
        fh.write(content)

    keys = parse_vcf(vcf_gz)
    assert keys == [
        "GRCh38:17:43094464:G:A",
        "GRCh38:17:43094464:G:T",
    ]


def test_evaluate_variant_all_branches() -> None:
    # UPGRADE: VUS -> Pathogenic + rare in SAS
    up = evaluate_variant(
        {"clinical_sig": "VUS"},
        {"clinical_sig": "Pathogenic"},
        {"af_global": 0.00001, "af_sas": 0.0},
        variation_id=12345,
    )
    assert up["alert_type"] == "UPGRADE"
    assert "CLINVAR_FLIP" in up["triggered_rules"]
    assert "RARE_IN_SAS" in up["triggered_rules"]
    assert up["clinvar_url"] == "https://www.ncbi.nlm.nih.gov/clinvar/variation/12345/"

    # DOWNGRADE: VUS -> Benign + common in SAS
    down = evaluate_variant(
        {"clinical_sig": "VUS"},
        {"clinical_sig": "Benign"},
        {"af_global": 0.002, "af_sas": 0.06},
    )
    assert down["alert_type"] == "DOWNGRADE"
    assert "HIGH_AF_SAS_BA1_HINT" in down["triggered_rules"]
    assert "SAS_ENRICHED_VS_GLOBAL" in down["triggered_rules"]

    # CONFLICT: VUS -> Conflicting
    conf = evaluate_variant({"clinical_sig": "VUS"}, {"clinical_sig": "Conflicting"})
    assert conf["alert_type"] == "CONFLICT"
    assert "NEW_CONFLICT_SIGNAL" in conf["triggered_rules"]

    # EARLY_WARNING: stays VUS but common in South Asians
    warn = evaluate_variant(
        {"clinical_sig": "VUS"},
        {"clinical_sig": "VUS"},
        {"af_global": 0.001, "af_sas": 0.02},
    )
    assert warn["alert_type"] == "EARLY_WARNING"
    assert "COMMON_AF_SAS_BS1_HINT" in warn["triggered_rules"]

    # NO_CHANGE: stays VUS with rare AF
    same = evaluate_variant(
        {"clinical_sig": "VUS"},
        {"clinical_sig": "VUS"},
        {"af_global": 0.00001, "af_sas": 0.00005},
    )
    assert same["alert_type"] == "NO_CHANGE"
    assert build_clinvar_url(None) == ""


def test_end_to_end_pipeline_and_backtest(tmp_path: Path) -> None:
    snap1 = tmp_path / "s2021.txt"
    snap2 = tmp_path / "s2026.txt"
    base_cols = {
        "ReviewStatus": "criteria provided, single submitter",
        "LastEvaluated": "2020-01-01",
        "PhenotypeList": "Cancer",
        "Assembly": "GRCh38",
    }
    pd.DataFrame(
        [
            {
                **base_cols,
                "GeneSymbol": "BRCA1",
                "ClinicalSignificance": "Uncertain significance",
                "Chromosome": "17",
                "VariationID": "10",
                "RS# (dbSNP)": "10",
                "PositionVCF": "100",
                "ReferenceAlleleVCF": "A",
                "AlternateAlleleVCF": "G",
            },
            {
                **base_cols,
                "GeneSymbol": "BRCA2",
                "ClinicalSignificance": "Uncertain significance",
                "Chromosome": "13",
                "VariationID": "20",
                "RS# (dbSNP)": "20",
                "PositionVCF": "200",
                "ReferenceAlleleVCF": "C",
                "AlternateAlleleVCF": "T",
            },
            {
                **base_cols,
                "GeneSymbol": "TP53",
                "ClinicalSignificance": "Uncertain significance",
                "Chromosome": "17",
                "VariationID": "30",
                "RS# (dbSNP)": "30",
                "PositionVCF": "300",
                "ReferenceAlleleVCF": "G",
                "AlternateAlleleVCF": "A",
            },
        ]
    ).to_csv(snap1, sep="\t", index=False)

    pd.DataFrame(
        [
            {
                **base_cols,
                "GeneSymbol": "BRCA1",
                "ClinicalSignificance": "Pathogenic",
                "Chromosome": "17",
                "VariationID": "10",
                "RS# (dbSNP)": "10",
                "PositionVCF": "100",
                "ReferenceAlleleVCF": "A",
                "AlternateAlleleVCF": "G",
            },
            {
                **base_cols,
                "GeneSymbol": "BRCA2",
                "ClinicalSignificance": "Likely benign",
                "Chromosome": "13",
                "VariationID": "20",
                "RS# (dbSNP)": "20",
                "PositionVCF": "200",
                "ReferenceAlleleVCF": "C",
                "AlternateAlleleVCF": "T",
            },
            {
                **base_cols,
                "GeneSymbol": "TP53",
                "ClinicalSignificance": "Uncertain significance",
                "Chromosome": "17",
                "VariationID": "30",
                "RS# (dbSNP)": "30",
                "PositionVCF": "300",
                "ReferenceAlleleVCF": "G",
                "AlternateAlleleVCF": "A",
            },
        ]
    ).to_csv(snap2, sep="\t", index=False)

    processed = tmp_path / "processed"
    v_csv, s_csv = build_combined_csvs(
        [("2021-01", snap1), ("latest", snap2)],
        processed_dir=processed,
        gene_panel={"BRCA1", "BRCA2", "TP53"},
    )

    test_vcf = create_test_vcf_from_snapshots(
        v_csv, s_csv, tmp_path / "sample.vcf", snapshot_date="2021-01", limit=10
    )
    assert len(parse_vcf(test_vcf)) == 3

    summary = run_backtest_analysis(v_csv, s_csv, from_snapshot="2021-01", to_snapshot="latest")
    assert summary["total_baseline_vus_matched"] == 3
    assert summary["total_reclassified"] == 2
    assert summary["outcome_counts"]["Pathogenic"] == 1
    assert summary["outcome_counts"]["Benign"] == 1
    assert summary["outcome_counts"]["VUS"] == 1

    out_dir = tmp_path / "out"
    save_charts(summary, out_dir)
    write_markdown_report(summary, out_dir / "backtest_summary.md")
    assert (out_dir / "vus_outcomes.png").exists()
    assert (out_dir / "top_genes_reclassified.png").exists()
    assert (out_dir / "backtest_summary.md").exists()


def test_gnomad_helpers() -> None:
    assert variant_key_to_gnomad_id("GRCh38:17:43094464:G:A") == "17-43094464-G-A"
    payload = {
        "exome": {
            "ac": 2,
            "an": 1000,
            "populations": [{"id": "sas", "ac": 1, "an": 100}, {"id": "nfe", "ac": 1, "an": 900}],
        },
        "genome": {
            "ac": 2,
            "an": 1000,
            "populations": [{"id": "sas", "ac": 3, "an": 100}],
        },
    }
    af_global, af_sas = extract_combined_af(payload)
    assert af_global == pytest.approx(4 / 2000)
    assert af_sas == pytest.approx(4 / 200)
    assert extract_combined_af(None) is None
