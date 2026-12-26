from src.rules.classification_utils import normalize, meaningful


def test_classification_case_insensitive():
    assert normalize("Benign") == normalize("BENIGN")


def test_conflicting_terms_are_normalized():
    old = "Conflicting interpretations of pathogenicity"
    new = "Conflicting classifications of pathogenicity"
    assert normalize(old) == normalize(new)


def test_meaningless_classifications_are_removed():
    values = {"Benign", "-", "not provided", ""}
    assert meaningful(values) == {"Benign"}


def test_uncertain_significance_is_preserved():
    assert meaningful({"Uncertain significance"}) == {
        "Uncertain significance"
    }
