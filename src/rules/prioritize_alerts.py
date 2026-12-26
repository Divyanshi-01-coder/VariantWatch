
import pandas as pd

INPUT_FILE = "data/processed/classification_changes.csv"
OUTPUT_FILE = "data/processed/prioritized_alerts.csv"


def assign_priority(old_classification, new_classification):

    old = old_classification.lower().strip()
    new = new_classification.lower().strip()

    pathogenic_terms = (
        "pathogenic",
        "likely pathogenic"
    )

    old_is_vus = old == "uncertain significance"

    new_is_pathogenic = (
        "pathogenic" in new
        and "benign" not in new
        and "conflicting" not in new
    )

    if old_is_vus and new_is_pathogenic:
        return "High"

    elif "conflicting" in old or "conflicting" in new:
        return "Review Required"

    elif old_is_vus or new == "uncertain significance":
        return "Review Required"

    elif any(term in new for term in pathogenic_terms):
        return "Review Required"

    else:
        return "Other"


def main():

    df = pd.read_csv(INPUT_FILE)

    df["priority"] = df.apply(
        lambda row: assign_priority(
            str(row["old_classification"]),
            str(row["new_classification"])
        ),
        axis=1
    )

    priority_order = {
        "High": 0,
        "Review Required": 1,
        "Other": 2
    }

    df["priority_order"] = df["priority"].map(priority_order)

    df = df.sort_values("priority_order")
    df = df.drop(columns=["priority_order"])

    df.to_csv(OUTPUT_FILE, index=False)

    print("Improved alert prioritization completed!")
    print("\nPriority distribution:")
    print(df["priority"].value_counts())

    print("\nReport saved:", OUTPUT_FILE)


if __name__ == "__main__":
    main()
