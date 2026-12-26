import os
import streamlit as st
import sqlite3
import pandas as pd
import plotly.express as px
from pathlib import Path as FilePath
import sys
sys.path.insert(0, str(FilePath(__file__).resolve().parents[2]))
from src.rules.vus_tracker import get_vus_variants

DB_FILE = "variantwatch_v2.db"

st.set_page_config(
    page_title="VariantWatch",
    page_icon="🧬",
    layout="wide"
)

st.title("🧬 VariantWatch")
st.caption("ClinVar Genetic Variant Tracking and Evidence Monitoring")

@st.cache_data
def load_data():
    conn = sqlite3.connect(DB_FILE)

    variants = pd.read_sql_query("""
        SELECT v.variant_key, v.chromosome, v.position,
               s.gene_symbol, s.clinvar_variation_id,
               s.clinical_significance, s.review_status,
               s.condition_name, s.last_evaluated
        FROM variants v
        JOIN clinvar_snapshots s
        ON v.variant_id = s.variant_id
    """, conn)

    conn.close()
    return variants

df = load_data()

# Summary statistics
total = len(df)
vus_df = get_vus_variants()
vus = len(vus_df)
genes = df["gene_symbol"].nunique()

col1, col2, col3 = st.columns(3)
col1.metric("Total Records", f"{total:,}")
col2.metric("Latest Snapshot VUS", f"{vus:,}")
col3.metric("Gene Groups", genes)

st.divider()

# Gene distribution
st.subheader("Gene-wise Variant Distribution")

gene_counts = (
    df["gene_symbol"]
    .value_counts()
    .reset_index()
)
gene_counts.columns = ["Gene", "Records"]

fig = px.bar(
    gene_counts,
    x="Gene",
    y="Records",
    title="Variants across Gene Groups"
)
st.plotly_chart(fig, use_container_width=True)

# Clinical significance
st.subheader("Clinical Classification Distribution")

class_counts = (
    df["clinical_significance"]
    .fillna("Missing")
    .value_counts()
    .reset_index()
)
class_counts.columns = ["Classification", "Count"]

fig2 = px.pie(
    class_counts,
    names="Classification",
    values="Count",
    title="ClinVar Classifications"
)
st.plotly_chart(fig2, use_container_width=True)

# VUS records
st.subheader("VUS Variant Explorer")

# VUS data comes from the latest snapshot tracker

gene_options = ["All"] + sorted(
    vus_df["gene_symbol"].dropna().unique().tolist()
)

selected_gene = st.selectbox(
    "Filter by gene",
    gene_options
)

if selected_gene != "All":
    vus_df = vus_df[
        vus_df["gene_symbol"] == selected_gene
    ]

search = st.text_input("Search variant key")

if search:
    vus_df = vus_df[
        vus_df["variant_key"].str.contains(
            search, case=False, na=False
        )
    ]

st.dataframe(vus_df, use_container_width=True)

st.caption(
    "Data source: ClinVar. This dashboard displays database "
    "evidence and does not provide clinical diagnoses."
)

st.header("Prioritized Variant Alerts")

priority_file = "data/processed/prioritized_alerts.csv"

if os.path.exists(priority_file):

    priority_df = pd.read_csv(priority_file)

    col1, col2, col3 = st.columns(3)

    col1.metric(
        "High Priority",
        len(priority_df[priority_df["priority"] == "High"])
    )

    col2.metric(
        "Review Required",
        len(priority_df[priority_df["priority"] == "Review Required"])
    )

    col3.metric(
        "Other Changes",
        len(priority_df[priority_df["priority"] == "Other"])
    )

    selected_priority = st.selectbox(
        "Filter by Priority",
        ["All", "High", "Review Required", "Other"]
    )

    if selected_priority != "All":
        priority_df = priority_df[
            priority_df["priority"] == selected_priority
        ]

    st.dataframe(priority_df, use_container_width=True)

else:
    st.warning("Prioritized alerts file not found.")


