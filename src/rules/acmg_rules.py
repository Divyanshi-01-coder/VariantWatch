"""Deterministic, transparent ACMG-inspired rule engine (Person 1).

Disclaimer:
    This module implements transparent *ACMG-inspired heuristics* for research
    and decision-support prioritization ONLY. It is NOT a certified clinical
    diagnostic tool and never uses black-box LLM guessing to assign grades.

Outputs match Person 2's ``reclassification_alerts`` SQL table columns:
    alert_type      : 'UPGRADE' | 'DOWNGRADE' | 'CONFLICT' | 'EARLY_WARNING' | 'NO_CHANGE'
    triggered_rules : comma-separated rule tags (e.g. 'CLINVAR_FLIP,RARE_IN_SAS')
    clinvar_url     : direct clickable NCBI ClinVar reference link
"""

from __future__ import annotations

from typing import Dict, List, Mapping, Optional

# Allele-frequency thresholds (ACMG-inspired screening heuristics)
AF_STANDALONE_BENIGN_HINT = 0.05  # BA1-like: >= 5% allele frequency
AF_STRONG_BENIGN_HINT = 0.01      # BS1-like: >= 1% allele frequency
AF_RARE_THRESHOLD = 0.0001        # PM2-like: < 0.01% allele frequency

# Severity ranking to distinguish upgrades vs. downgrades cleanly
SIG_RANK: Dict[str, int] = {
    "Benign": 1,
    "VUS": 2,
    "Conflicting": 2,
    "Pathogenic": 3,
}


def build_clinvar_url(variation_id: Optional[object]) -> str:
    """Return direct NCBI ClinVar URL when variation_id is available."""
    if variation_id is None:
        return ""
    raw = str(variation_id).strip()
    if raw.endswith(".0"):
        raw = raw[:-2]
    if raw.isdigit():
        return f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{raw}/"
    return ""


def _parse_float(value: object) -> Optional[float]:
    if value is None:
        return None
    text = str(value).strip()
    if text == "" or text.lower() in {"nan", "none", "na", "-"}:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def evaluate_variant(
    old_row: Mapping[str, object],
    new_row: Mapping[str, object],
    freq_row: Optional[Mapping[str, object]] = None,
    variation_id: Optional[object] = None,
) -> Dict[str, str]:
    """Compare two ClinVar snapshot rows + optional population frequency row.

    Args:
        old_row: dict/Series with at least {'clinical_sig', 'snapshot_date'}.
        new_row: dict/Series with at least {'clinical_sig', 'snapshot_date'}.
        freq_row: optional dict/Series with {'af_global', 'af_sas'}.
        variation_id: optional NCBI ClinVar VariationID for the citation URL.

    Returns:
        Dict with keys: 'old_sig', 'new_sig', 'alert_type', 'triggered_rules', 'clinvar_url'.
    """
    old_sig = str(old_row.get("clinical_sig", "")).strip() or "Other"
    new_sig = str(new_row.get("clinical_sig", "")).strip() or "Other"
    rules: List[str] = []

    # 1. Official ClinVar classification change
    alert_type = "NO_CHANGE"
    if old_sig != new_sig:
        if new_sig == "Conflicting":
            alert_type = "CONFLICT"
            rules.append("NEW_CONFLICT_SIGNAL")
        elif old_sig in SIG_RANK and new_sig in SIG_RANK:
            rules.append("CLINVAR_FLIP")
            old_rank = SIG_RANK[old_sig]
            new_rank = SIG_RANK[new_sig]
            if new_rank > old_rank:
                alert_type = "UPGRADE"
            elif new_rank < old_rank:
                alert_type = "DOWNGRADE"
            elif new_sig == "VUS" and old_sig == "Conflicting":
                # Resolved back to VUS from Conflicting
                alert_type = "EARLY_WARNING"
        else:
            rules.append("CLINVAR_FLIP")

    # 2. Population allele-frequency evidence (South Asian + Global)
    if freq_row is not None:
        af_global = _parse_float(freq_row.get("af_global"))
        af_sas = _parse_float(freq_row.get("af_sas"))

        if af_sas is not None and af_sas >= AF_STANDALONE_BENIGN_HINT:
            rules.append("HIGH_AF_SAS_BA1_HINT")
        elif af_sas is not None and af_sas >= AF_STRONG_BENIGN_HINT:
            rules.append("COMMON_AF_SAS_BS1_HINT")

        if af_global is not None and af_global >= AF_STANDALONE_BENIGN_HINT:
            rules.append("HIGH_AF_GLOBAL_BA1_HINT")
        elif af_global is not None and af_global >= AF_STRONG_BENIGN_HINT:
            rules.append("COMMON_AF_GLOBAL_BS1_HINT")

        if af_sas is not None and af_sas < AF_RARE_THRESHOLD:
            rules.append("RARE_IN_SAS")

        # Spot notable ancestry divergence (much more common in South Asians than global)
        if (
            af_sas is not None
            and af_global is not None
            and af_global > 0
            and af_sas >= 5 * af_global
            and af_sas >= 0.001
        ):
            rules.append("SAS_ENRICHED_VS_GLOBAL")

        # Early-warning trigger when still labeled VUS but strong frequency hint exists
        if alert_type == "NO_CHANGE" and new_sig == "VUS":
            if any(
                tag in rules
                for tag in (
                    "HIGH_AF_SAS_BA1_HINT",
                    "COMMON_AF_SAS_BS1_HINT",
                    "HIGH_AF_GLOBAL_BA1_HINT",
                    "SAS_ENRICHED_VS_GLOBAL",
                )
            ):
                alert_type = "EARLY_WARNING"

    return {
        "old_sig": old_sig,
        "new_sig": new_sig,
        "alert_type": alert_type,
        "triggered_rules": ",".join(rules),
        "clinvar_url": build_clinvar_url(variation_id),
    }
