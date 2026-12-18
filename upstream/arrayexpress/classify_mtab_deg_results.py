import csv
import os
from collections import Counter, defaultdict
from pathlib import Path


RUN_LOG = (Path(__file__).resolve().parents[2] / 'work') / "arrayexpress/deg_work/geo_like_deg_results/deg_run_log.tsv"
CLASS_DIR = (Path(__file__).resolve().parents[2] / 'work') / "arrayexpress/deg_work/geo_like_inputs/class"
SDRF_ROOT = (Path(__file__).resolve().parents[2] / 'work') / "arrayexpress/sdrf/sdrf_mtab"
OUT_DIR = (Path(__file__).resolve().parents[2] / 'work') / "arrayexpress/deg_work/geo_like_deg_results"


NORMAL_LIKE = {
    "",
    "none",
    "normal",
    "healthy",
    "control",
    "disease free",
    "disease_free",
    "not applicable",
    "not_applicable",
    "uninfected",
}


def normalize(text: str) -> str:
    return " ".join(str(text or "").strip().split())


def read_tsv(path: Path):
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows, fieldnames):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def load_sdrf(dataset_id: str):
    path = SDRF_ROOT / f"{dataset_id}.sdrf.txt"
    rows = []
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rows.append({k: normalize(v) for k, v in row.items()})
    return rows


def build_sample_map(rows):
    sample_map = {}
    for row in rows:
        source = normalize(row.get("Source Name", ""))
        if source and source not in sample_map:
            sample_map[source] = row
    return sample_map


def extract_state_values(sample_rows):
    values = set()
    for row in sample_rows:
        for key, value in row.items():
            low_key = key.lower()
            if "disease" in low_key or "infect" in low_key:
                value = normalize(value).lower()
                if value:
                    values.add(value)
    return values


def collapse_state(values):
    cleaned = {value for value in values if value not in {"na", "n/a"}}
    if not cleaned:
        return "N", ""
    if all(value in NORMAL_LIKE for value in cleaned):
        return "N", "|".join(sorted(cleaned))
    return "D", "|".join(sorted(cleaned))


def classify_comparison(comparison_id: str, control_state: str, case_state: str):
    if "__disease_vs_control__" in comparison_id:
        return "N-D"
    if "__treated_vs_untreated__" in comparison_id:
        if control_state == "N" and case_state == "N":
            return "N-N(+)"
        if control_state == "D" and case_state == "D":
            return "D-D(+)"
        if control_state == "N" and case_state == "D":
            return "N-D(+)"
        if control_state == "D" and case_state == "N":
            return "N(+)-D(+)"
    return "UNCLASSIFIED"


def main():
    run_rows = read_tsv(RUN_LOG)
    ok_datasets = [row["dataset_id"] for row in run_rows if row["status"] == "ok"]

    comparison_rows = []
    dataset_summary = defaultdict(set)
    class_counter = Counter()

    for dataset_id in ok_datasets:
        sdrf_rows = load_sdrf(dataset_id)
        sample_map = build_sample_map(sdrf_rows)
        for class_path in sorted(CLASS_DIR.glob(f"{dataset_id}__*.tsv")):
            class_df = read_tsv(class_path)
            control_samples = [normalize(row["sample_id"]) for row in class_df if row["group"] == "control"]
            case_samples = [normalize(row["sample_id"]) for row in class_df if row["group"] == "case"]

            control_rows = [sample_map[sample] for sample in control_samples if sample in sample_map]
            case_rows = [sample_map[sample] for sample in case_samples if sample in sample_map]

            control_state, control_values = collapse_state(extract_state_values(control_rows))
            case_state, case_values = collapse_state(extract_state_values(case_rows))
            result_class = classify_comparison(class_path.stem, control_state, case_state)

            comparison_rows.append(
                {
                    "dataset_id": dataset_id,
                    "comparison_id": class_path.stem,
                    "classification": result_class,
                    "control_state": control_state,
                    "case_state": case_state,
                    "control_state_values": control_values,
                    "case_state_values": case_values,
                }
            )
            dataset_summary[dataset_id].add(result_class)
            class_counter[result_class] += 1

    dataset_rows = []
    for dataset_id in sorted(dataset_summary):
        labels = sorted(dataset_summary[dataset_id])
        dataset_rows.append(
            {
                "dataset_id": dataset_id,
                "classification_labels": "|".join(labels),
                "classification_count": str(len(labels)),
            }
        )

    summary_rows = [
        {"classification": label, "comparison_count": str(count)}
        for label, count in sorted(class_counter.items())
    ]

    write_tsv(
        OUT_DIR / "mtab_deg_comparison_classification.tsv",
        comparison_rows,
        [
            "dataset_id",
            "comparison_id",
            "classification",
            "control_state",
            "case_state",
            "control_state_values",
            "case_state_values",
        ],
    )
    write_tsv(
        OUT_DIR / "mtab_deg_dataset_classification.tsv",
        dataset_rows,
        ["dataset_id", "classification_labels", "classification_count"],
    )
    write_tsv(
        OUT_DIR / "mtab_deg_classification_summary.tsv",
        summary_rows,
        ["classification", "comparison_count"],
    )

    print("datasets", len(dataset_rows))
    print("comparisons", len(comparison_rows))
    for row in summary_rows:
        print(row["classification"], row["comparison_count"])


if __name__ == "__main__":
    main()
