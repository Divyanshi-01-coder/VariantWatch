"""Integration tests for combined Person 1 + Person 2 SQL & query layer."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

import src.db.database as db_mod
from src.db.load_snapshots import load_csvs_into_db
from src.db.queries import get_classification_changes, get_variant_history, get_vus_by_gene
from src.ingest.parse_vcf import create_test_vcf_from_snapshots, parse_vcf
from src.rules.acmg_rules import evaluate_variant


def test_sql_load_lag_history_and_rule_integration(tmp_path: Path, monkeypatch) -> None:
    # Point database module at a temporary SQLite DB for isolated testing
    temp_db = tmp_path / "test_vw.db"
    monkeypatch.setattr(db_mod, "DB_FILE", temp_db)

    proc_dir = tmp_path / "processed"
    proc_dir.mkdir(parents=True)

    pd.DataFrame(
        [
            {
                "variant_key": "GRCh38:17:43094464:G:A",
                "chrom": "17",
                "pos": "43094464",
                "ref": "G",
                "alt": "A",
                "gene": "BRCA1",
                "variation_id": "12345",
                "rs_id": "rs80357906",
            },
            {
                "variant_key": "GRCh38:13:32338410:C:T",
                "chrom": "13",
                "pos": "32338410",
                "ref": "C",
                "alt": "T",
                "gene": "BRCA2",
                "variation_id": "67890",
                "rs_id": "rs11111",
            },
        ]
    ).to_csv(proc_dir / "variants.csv", index=False)

    pd.DataFrame(
        [
            {
                "variant_key": "GRCh38:17:43094464:G:A",
                "snapshot_date": "2021-01",
                "clinical_sig": "VUS",
                "review_status": "criteria provided, single submitter",
                "last_evaluated": "2020-05-01",
                "phenotype_list": "Breast cancer",
            },
            {
                "variant_key": "GRCh38:17:43094464:G:A",
                "snapshot_date": "latest",
                "clinical_sig": "Pathogenic",
                "review_status": "reviewed by expert panel",
                "last_evaluated": "2025-02-01",
                "phenotype_list": "Breast cancer",
            },
            {
                "variant_key": "GRCh38:13:32338410:C:T",
                "snapshot_date": "2021-01",
                "clinical_sig": "VUS",
                "review_status": "criteria provided, single submitter",
                "last_evaluated": "2020-06-01",
                "phenotype_list": "Ovarian cancer",
            },
            {
                "variant_key": "GRCh38:13:32338410:C:T",
                "snapshot_date": "latest",
                "clinical_sig": "VUS",
                "review_status": "criteria provided, single submitter",
                "last_evaluated": "2024-06-01",
                "phenotype_list": "Ovarian cancer",
            },
        ]
    ).to_csv(proc_dir / "clinvar_snapshots.csv", index=False)

    pd.DataFrame(
        [
            {
                "variant_key": "GRCh38:17:43094464:G:A",
                "af_global": 0.00001,
                "af_sas": 0.0,
                "source": "gnomad_r4",
            },
            {
                "variant_key": "GRCh38:13:32338410:C:T",
                "af_global": 0.001,
                "af_sas": 0.02,
                "source": "gnomad_r4",
            },
        ]
    ).to_csv(proc_dir / "population_freq.csv", index=False)

    counts = load_csvs_into_db(processed_dir=proc_dir)
    assert counts == {"variants": 2, "clinvar_snapshots": 4, "population_freq": 4}

    # Verify real gene_symbol & variation_id preserved in history query
    hist = get_variant_history("GRCh38:17:43094464:G:A")
    assert len(hist) == 2
    assert hist[0]["gene_symbol"] == "BRCA1"
    assert hist[0]["clinvar_variation_id"] == "12345"
    assert hist[0]["clinical_significance"] == "VUS"
    assert hist[1]["clinical_significance"] == "Pathogenic"

    # Verify SQL LAG() detects the flip
    changes = get_classification_changes()
    assert len(changes) == 1
    assert changes[0]["variant_key"] == "GRCh38:17:43094464:G:A"
    assert changes[0]["previous_classification"] == "VUS"
    assert changes[0]["clinical_significance"] == "Pathogenic"

    # Verify VUS lookup by gene
    vus_brca2 = get_vus_by_gene("BRCA2")
    assert len(vus_brca2) == 2

    # Verify VCF -> evaluate_variant integration
    vcf_path = create_test_vcf_from_snapshots(
        proc_dir / "variants.csv",
        proc_dir / "clinvar_snapshots.csv",
        tmp_path / "sample.vcf",
        snapshot_date="2021-01",
    )
    keys = parse_vcf(vcf_path)
    assert len(keys) == 2

    eval_res = evaluate_variant(
        {"clinical_sig": hist[0]["clinical_significance"]},
        {"clinical_sig": hist[1]["clinical_significance"]},
        {"af_global": 0.00001, "af_sas": 0.0},
        variation_id=hist[1]["clinvar_variation_id"],
    )
    assert eval_res["alert_type"] == "UPGRADE"
    assert "CLINVAR_FLIP" in eval_res["triggered_rules"]
    assert "RARE_IN_SAS" in eval_res["triggered_rules"]
    assert eval_res["clinvar_url"].endswith("/12345/")
