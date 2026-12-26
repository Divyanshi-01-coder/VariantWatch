def normalize(value):
    value = value.strip().lower()
    value = value.replace(
        "conflicting interpretations of pathogenicity",
        "conflicting classifications of pathogenicity"
    )
    return value


def meaningful(values):
    return {
        value for value in values
        if value and value.lower() not in ("-", "not provided")
        and not value.lower().startswith("no classification")
    }
