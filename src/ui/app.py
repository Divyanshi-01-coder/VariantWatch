"""Unified VariantWatch Streamlit Dashboard (Person 1 + Person 2 merged).

Connects directly to the shared SQLite database (src/db/database.py),
zero-PHI VCF parser (src/ingest/parse_vcf.py), and deterministic rule
engine (src/rules/acmg_rules.py).

Run locally:
    streamlit run src/ui/app.py
"""

from __future__ import annotations

import sys
from pathlib import Path
from tempfile import NamedTemporaryFile
from uuid import uuid4

import pandas as pd
import plotly.express as px
import streamlit as st

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.db.database import DB_FILE, IS_DEMO_MODE, get_connection
from src.db.queries import get_classification_changes, get_variant_history
from src.ingest.common import standardize_clinical_sig
from src.ingest.parse_vcf import parse_vcf
from src.rules.acmg_rules import evaluate_variant

DEMO_VCF_PATH = PROJECT_ROOT / "demo_data" / "sample_2021_vus.vcf"

st.set_page_config(page_title="VariantWatch", page_icon="🧬", layout="wide")
st.title("VariantWatch")
st.caption(
    "Zero-PHI ClinVar VUS Reclassification & South Asian Allele-Frequency Monitor "
    "(research decision-support prototype — not clinical diagnosis)."
)
if IS_DEMO_MODE:
    st.info(
        "Running in **Public Demo Mode** (compact real subset of ClinVar 2021-01 → latest + "
        "gnomAD v4 South Asian frequencies). Click **Try Demo VCF** below to test instantly!"
    )


@st.cache_data(ttl=120)
def load_overview_stats() -> dict:
    conn = get_connection()
    try:
        variants = conn.execute("SELECT COUNT(*) FROM variants").fetchone()[0]
        snapshots = conn.execute("SELECT COUNT(*) FROM clinvar_snapshots").fetchone()[0]
        freqs = conn.execute("SELECT COUNT(*) FROM population_freq").fetchone()[0]
        genes_df = pd.read_sql_query(
            """
            SELECT COALESCE(gene_symbol, 'Unknown') AS Gene, COUNT(*) AS Records
            FROM clinvar_snapshots
            WHERE snapshot_date = 'latest'
            GROUP BY Gene
            ORDER BY Records DESC
            """,
            conn,
        )
        class_df = pd.read_sql_query(
            """
            SELECT COALESCE(clinical_significance, 'Missing') AS Classification,
                   COUNT(*) AS Count
            FROM clinvar_snapshots
            WHERE snapshot_date = 'latest'
            GROUP BY Classification
            ORDER BY Count DESC
            """,
            conn,
        )
        return {
            "variants": int(variants),
            "snapshots": int(snapshots),
            "freqs": int(freqs),
            "genes_df": genes_df,
            "class_df": class_df,
        }
    finally:
        conn.close()


def _process_vcf_bytes(filename: str, raw_bytes: bytes) -> tuple[str, int, int, pd.DataFrame]:
    suffix = ".vcf.gz" if filename.lower().endswith(".vcf.gz") else ".vcf"
    batch_id = str(uuid4())
    temp_path: Path | None = None
    conn = get_connection()
    records = []
    skipped = 0

    try:
        with NamedTemporaryFile(delete=False, suffix=suffix) as tmp:
            tmp.write(raw_bytes)
            temp_path = Path(tmp.name)

        keys = parse_vcf(temp_path)
        for key in keys:
            rows = conn.execute(
                """
                SELECT s.variant_id, s.snapshot_date, s.clinical_significance,
                       s.clinvar_variation_id, s.gene_symbol
                FROM variants v
                JOIN clinvar_snapshots s ON v.variant_id = s.variant_id
                WHERE v.variant_key = ?
                ORDER BY CASE WHEN s.snapshot_date = 'latest' THEN '9999-99'
                              ELSE s.snapshot_date END
                """,
                (key,),
            ).fetchall()

            if not rows:
                skipped += 1
                continue

            old = dict(rows[0])
            new = dict(rows[-1])
            freq = conn.execute(
                """
                SELECT
                    MAX(CASE WHEN LOWER(population_name) = 'global'
                        THEN allele_frequency END) AS af_global,
                    MAX(CASE WHEN UPPER(population_name) = 'SAS'
                        THEN allele_frequency END) AS af_sas
                FROM population_freq p
                JOIN variants v ON p.variant_id = v.variant_id
                WHERE v.variant_key = ?
                """,
                (key,),
            ).fetchone()
            freq_row = dict(freq) if freq else None

            res = evaluate_variant(
                {
                    "clinical_sig": standardize_clinical_sig(old["clinical_significance"])
                    if old["clinical_significance"] not in {"Pathogenic", "Benign", "VUS", "Conflicting"}
                    else old["clinical_significance"],
                    "snapshot_date": old["snapshot_date"],
                },
                {
                    "clinical_sig": standardize_clinical_sig(new["clinical_significance"])
                    if new["clinical_significance"] not in {"Pathogenic", "Benign", "VUS", "Conflicting"}
                    else new["clinical_significance"],
                    "snapshot_date": new["snapshot_date"],
                },
                freq_row=freq_row,
                variation_id=new["clinvar_variation_id"],
            )

            if res["alert_type"] == "NO_CHANGE" and not res["triggered_rules"]:
                continue

            af_global = freq_row.get("af_global") if freq_row else None
            af_sas = freq_row.get("af_sas") if freq_row else None

            try:
                conn.execute(
                    """
                    INSERT INTO reclassification_alerts (
                        variant_id, batch_id, old_classification, new_classification,
                        old_snapshot_date, new_snapshot_date, alert_type,
                        triggered_rules, clinvar_url, af_global, af_sas
                    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        new["variant_id"],
                        batch_id,
                        res["old_sig"],
                        res["new_sig"],
                        old["snapshot_date"],
                        new["snapshot_date"],
                        res["alert_type"],
                        res["triggered_rules"],
                        res["clinvar_url"],
                        af_global,
                        af_sas,
                    ),
                )
            except Exception:
                # Gracefully continue even on read-only cloud containers
                pass
            records.append(
                {
                    "variant_key": key,
                    "gene": new.get("gene_symbol") or "Unknown",
                    "from_snapshot": old["snapshot_date"],
                    "to_snapshot": new["snapshot_date"],
                    "old_sig": res["old_sig"],
                    "new_sig": res["new_sig"],
                    "alert_type": res["alert_type"],
                    "af_global": af_global,
                    "af_sas": af_sas,
                    "triggered_rules": res["triggered_rules"],
                    "clinvar_url": res["clinvar_url"],
                }
            )

        conn.commit()
        return batch_id, len(keys), skipped, pd.DataFrame(records)
    finally:
        conn.close()
        if temp_path and temp_path.exists():
            temp_path.unlink()


if not DB_FILE.exists():
    st.error(
        f"Database not found at `{DB_FILE}`. Run:\n\n"
        "`python -m src.db.load_snapshots`"
    )
    st.stop()

overview = load_overview_stats()

# Top summary KPIs
c1, c2, c3, c4 = st.columns(4)
c1.metric("Unique Variants", f"{overview['variants']:,}")
c2.metric("Snapshot Records", f"{overview['snapshots']:,}")
c3.metric("gnomAD Freq Rows", f"{overview['freqs']:,}")
c4.metric("Clinical Genes", len(overview["genes_df"]))

st.divider()

# ------------------------------------------------------------------
# 1. Live Zero-PHI VCF Upload & Reclassification Alerts
# ------------------------------------------------------------------
st.header("1. Upload Anonymous VCF to Check Reclassifications")
u_col, d_col = st.columns([3, 1])
with u_col:
    uploaded = st.file_uploader(
        "Upload a .vcf or .vcf.gz file (headers & patient genotypes are ignored automatically)",
        type=["vcf", "gz"],
    )
with d_col:
    st.write("")
    st.write("")
    if DEMO_VCF_PATH.exists():
        if st.button("Try Demo VCF (500 Variants)", use_container_width=True):
            with st.spinner("Running demo 2021-01 VUS VCF against ClinVar + gnomAD v4..."):
                batch_id, total_keys, skipped, alerts_df = _process_vcf_bytes(
                    DEMO_VCF_PATH.name, DEMO_VCF_PATH.read_bytes()
                )
            st.session_state["last_batch"] = (batch_id, total_keys, skipped, alerts_df)

if uploaded is not None:
    if st.button("Analyze VCF", type="primary"):
        with st.spinner("Parsing anonymous coordinates & checking ClinVar + gnomAD v4..."):
            batch_id, total_keys, skipped, alerts_df = _process_vcf_bytes(
                uploaded.name, uploaded.getvalue()
            )
        st.session_state["last_batch"] = (batch_id, total_keys, skipped, alerts_df)

if "last_batch" in st.session_state:
    batch_id, total_keys, skipped, alerts_df = st.session_state["last_batch"]
    st.success(
        f"Batch `{batch_id[:8]}…` complete — **{total_keys:,}** variants checked, "
        f"**{len(alerts_df):,}** alerts generated, **{skipped:,}** unmatched."
    )

    if not alerts_df.empty:
        k1, k2, k3, k4 = st.columns(4)
        k1.metric("UPGRADE (→ Pathogenic)", int((alerts_df["alert_type"] == "UPGRADE").sum()))
        k2.metric("DOWNGRADE (→ Benign)", int((alerts_df["alert_type"] == "DOWNGRADE").sum()))
        k3.metric("CONFLICT", int((alerts_df["alert_type"] == "CONFLICT").sum()))
        k4.metric("EARLY_WARNING", int((alerts_df["alert_type"] == "EARLY_WARNING").sum()))

        f1, f2, f3 = st.columns(3)
        gene_opts = ["All"] + sorted(alerts_df["gene"].dropna().unique().tolist())
        sel_gene = f1.selectbox("Filter Gene", gene_opts, key="alert_gene")
        type_opts = ["All"] + sorted(alerts_df["alert_type"].dropna().unique().tolist())
        sel_type = f2.selectbox("Filter Alert Type", type_opts, key="alert_type")
        only_sas = f3.checkbox("Only variants with gnomAD af_sas present")

        view_df = alerts_df.copy()
        if sel_gene != "All":
            view_df = view_df[view_df["gene"] == sel_gene]
        if sel_type != "All":
            view_df = view_df[view_df["alert_type"] == sel_type]
        if only_sas:
            view_df = view_df[view_df["af_sas"].notna()]

        st.dataframe(
            view_df,
            use_container_width=True,
            hide_index=True,
            column_config={"clinvar_url": st.column_config.LinkColumn("ClinVar Link")},
        )
        st.download_button(
            "Download Filtered Alerts (CSV)",
            data=view_df.to_csv(index=False).encode("utf-8"),
            file_name=f"variantwatch_alerts_{batch_id[:8]}.csv",
            mime="text/csv",
        )
    else:
        st.info("No classification changes or frequency flags found in this VCF.")

st.divider()

# ------------------------------------------------------------------
# 2. Overview Charts (Latest ClinVar Snapshot)
# ------------------------------------------------------------------
st.header("2. Database Overview (Latest ClinVar Snapshot)")
ch1, ch2 = st.columns(2)
with ch1:
    fig_genes = px.bar(
        overview["genes_df"],
        x="Gene",
        y="Records",
        title="Variants per Clinical Gene",
    )
    st.plotly_chart(fig_genes, use_container_width=True)
with ch2:
    fig_cls = px.pie(
        overview["class_df"],
        names="Classification",
        values="Count",
        title="ClinVar Classification Breakdown",
    )
    st.plotly_chart(fig_cls, use_container_width=True)

st.divider()

# ------------------------------------------------------------------
# 3. Historical Timeline Explorer (SQL LAG() Query)
# ------------------------------------------------------------------
st.header("3. Variant History & SQL LAG() Change Explorer")
changes = get_classification_changes(limit=200)
if changes:
    changes_df = pd.DataFrame(changes)
    st.dataframe(changes_df.head(50), use_container_width=True, hide_index=True)
    selected_key = st.selectbox(
        "Inspect complete snapshot history for a changed variant:",
        options=sorted(changes_df["variant_key"].unique().tolist()),
    )
    if selected_key:
        hist = get_variant_history(selected_key)
        st.dataframe(pd.DataFrame(hist), use_container_width=True, hide_index=True)
else:
    st.info("No cross-snapshot changes found yet. Load multiple snapshots to populate timelines.")

st.caption(
    "Data sources: NCBI ClinVar & gnomAD v4 (GRCh38). For research review only — not clinical diagnosis."
)
