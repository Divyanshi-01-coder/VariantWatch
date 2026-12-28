"""Classification text helpers used by Person 2's classification tests."""

from __future__ import annotations

from typing import Iterable, Set

IGNORED_VALUES = {"", "-", "na", "n/a", "not provided", "none"}


def normalize(label: object) -> str:
    """Lowercase and unify historical ClinVar conflicting phrasing."""
    if label is None:
        return ""
    text = str(label).strip().lower()
    if text in {
        "conflicting interpretations of pathogenicity",
        "conflicting classifications of pathogenicity",
    }:
        return "conflicting classifications of pathogenicity"
    return text


def meaningful(values: Iterable[object]) -> Set[str]:
    """Filter out empty / placeholder ClinVar classification values."""
    result: Set[str] = set()
    for val in values:
        raw = str(val).strip() if val is not None else ""
        if raw.lower() not in IGNORED_VALUES:
            result.add(raw)
    return result
