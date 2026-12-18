from pathlib import Path
import csv
import os
from collections import Counter, defaultdict


ROOT = os.path.join(str((Path(__file__).resolve().parents[2] / 'work') / "arrayexpress"), "sdrf", "sdrf_mtab")
IN_DIR = os.path.join(str((Path(__file__).resolve().parents[2] / 'work') / "arrayexpress"), "mtab_filter_results")
OUT_DIR = os.path.join(str((Path(__file__).resolve().parents[2] / 'work') / "arrayexpress"), "mtab_filter_results_reviewed")

csv.field_size_limit(100000000)

CANONICAL_DISEASE_CONTROLS = [
    "normal",
    "healthy",
    "control",
    "none",
    "benign",
    "adjacent normal",
    "unaffected",
    "disease free",
    "disease-free",
    "non-infected control",
]

TIME_HINTS = ["fup", "follow", "baseline", "_bl", "6m", "month", "week", "day"]
COMPLEX_TREATMENT_HINTS = ["+", "recovery", "sire received", "offspring", "combination", "co-treatment"]
CONFOUNDER_COLUMNS = [
    "Characteristics[infect]",
    "Factor Value[infect]",
    "Characteristics[disease]",
    "Factor Value[disease]",
    "Characteristics[class]",
    "Factor Value[class]",
    "Characteristics[phenotype]",
    "Factor Value[phenotype]",
]
INDIVIDUAL_COLUMNS = [
    "Characteristics[individual]",
    "Comment[BioSD_SAMPLE]",
    "Comment[ENA_SAMPLE]",
]
TIME_COLUMNS = [
    "Factor Value[time]",
    "Characteristics[time]",
    "Characteristics[treatment period]",
]


def normalize(value):
    return " ".join(str(value or "").strip().split())


def load_sdrf_metadata(dataset_id):
    path = os.path.join(ROOT, f"{dataset_id}.sdrf.txt")
    metadata = {}
    with open(path, "r", encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            sample_name = normalize(row.get("Source Name", ""))
            if not sample_name:
                continue
            key = f"Source Name:{sample_name}"
            sample_meta = metadata.setdefault(key, {})
            for col, value in row.items():
                value = normalize(value)
                if value and col not in sample_meta:
                    sample_meta[col] = value
    return metadata


def split_ids(text):
    return [x for x in normalize(text).split(";") if x]


def has_canonical_control(control_values):
    text = normalize(control_values).lower()
    return any(token in text for token in CANONICAL_DISEASE_CONTROLS)


def repeated_individuals(sample_ids, metadata):
    counts = Counter()
    for sample_id in sample_ids:
        meta = metadata.get(sample_id, {})
        individual = ""
        for col in INDIVIDUAL_COLUMNS:
            if normalize(meta.get(col, "")):
                individual = normalize(meta[col])
                break
        if individual:
            counts[individual] += 1
    return {k: v for k, v in counts.items() if v > 1}


def has_time_structure(sample_ids, metadata):
    for sample_id in sample_ids:
        meta = metadata.get(sample_id, {})
        sample_name = sample_id.lower()
        if any(hint in sample_name for hint in TIME_HINTS):
            return True
        for col in TIME_COLUMNS:
            if normalize(meta.get(col, "")):
                return True
    return False


def collect_values(sample_ids, metadata, columns):
    values = defaultdict(set)
    for sample_id in sample_ids:
        meta = metadata.get(sample_id, {})
        for col in columns:
            value = normalize(meta.get(col, ""))
            if value:
                values[col].add(value)
    return {col: vals for col, vals in values.items() if vals}


def is_complex_treatment(row):
    text = " ".join(
        [
            normalize(row["control_values"]).lower(),
            normalize(row["case_values"]).lower(),
            normalize(row["matched_columns"]).lower(),
        ]
    )
    return any(hint in text for hint in COMPLEX_TREATMENT_HINTS)


def find_confounder_reason(control_ids, case_ids, metadata):
    control_vals = collect_values(control_ids, metadata, CONFOUNDER_COLUMNS)
    case_vals = collect_values(case_ids, metadata, CONFOUNDER_COLUMNS)
    for col in CONFOUNDER_COLUMNS:
        cset = control_vals.get(col, set())
        tset = case_vals.get(col, set())
        if not cset or not tset:
            continue
        combined = cset | tset
        if len(combined) <= 1:
            continue
        if len(cset) > 1 or len(tset) > 1:
            return f"confounded_by_{col}"
    return ""


def review_row(row, metadata):
    control_ids = split_ids(row["control_sample_ids"])
    case_ids = split_ids(row["case_sample_ids"])
    all_ids = control_ids + case_ids
    reasons = []

    if row["comparison_type"] == "disease_vs_control":
        if not has_canonical_control(row["control_values"]):
            reasons.append("noncanonical_disease_control")
        repeated = repeated_individuals(all_ids, metadata)
        if repeated and has_time_structure(all_ids, metadata):
            reasons.append("longitudinal_repeated_measure")

    if row["comparison_type"] == "treated_vs_untreated":
        confound_reason = find_confounder_reason(control_ids, case_ids, metadata)
        if confound_reason:
            reasons.append(confound_reason)
        if is_complex_treatment(row):
            reasons.append("complex_treatment_design")

    return reasons


def write_tsv(path, rows, fieldnames):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    comparisons_path = os.path.join(IN_DIR, "comparisons_passed_deduplicated.tsv")
    summary_path = os.path.join(IN_DIR, "dataset_filter_summary.tsv")

    comparison_rows = []
    with open(comparisons_path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            comparison_rows.append(row)

    metadata_cache = {}
    reviewed_rows = []
    excluded_rows = []
    stats = Counter()

    for row in comparison_rows:
        dataset_id = row["dataset_id"]
        if dataset_id not in metadata_cache:
            metadata_cache[dataset_id] = load_sdrf_metadata(dataset_id)
        reasons = review_row(row, metadata_cache[dataset_id])
        if reasons:
            flagged = dict(row)
            flagged["review_reasons"] = "|".join(reasons)
            excluded_rows.append(flagged)
            stats["excluded_rows"] += 1
            for reason in reasons:
                stats[reason] += 1
        else:
            reviewed_rows.append(row)
            stats["kept_rows"] += 1

    kept_by_dataset = Counter(row["dataset_id"] for row in reviewed_rows)
    reviewed_summary_rows = []
    with open(summary_path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            out = dict(row)
            out["comparison_count_reviewed"] = str(kept_by_dataset.get(row["dataset_id"], 0))
            if kept_by_dataset.get(row["dataset_id"], 0) > 0:
                out["status_reviewed"] = "passed"
            else:
                out["status_reviewed"] = "filtered_out"
            reviewed_summary_rows.append(out)

    write_tsv(
        os.path.join(OUT_DIR, "comparisons_passed_reviewed.tsv"),
        reviewed_rows,
        [
            "dataset_id",
            "comparison_type",
            "control_values",
            "case_values",
            "control_count",
            "case_count",
            "matched_columns",
            "control_sample_ids",
            "case_sample_ids",
        ],
    )
    write_tsv(
        os.path.join(OUT_DIR, "comparisons_excluded_manual_review.tsv"),
        excluded_rows,
        [
            "dataset_id",
            "comparison_type",
            "control_values",
            "case_values",
            "control_count",
            "case_count",
            "matched_columns",
            "control_sample_ids",
            "case_sample_ids",
            "review_reasons",
        ],
    )
    write_tsv(
        os.path.join(OUT_DIR, "dataset_filter_summary_reviewed.tsv"),
        reviewed_summary_rows,
        [
            "dataset_id",
            "sample_count",
            "status",
            "comparison_count",
            "phenotype_column_count",
            "error",
            "comparison_count_reviewed",
            "status_reviewed",
        ],
    )

    print("kept_rows", stats["kept_rows"])
    print("excluded_rows", stats["excluded_rows"])
    for key, value in sorted(stats.items()):
        if key not in {"kept_rows", "excluded_rows"}:
            print(key, value)


if __name__ == "__main__":
    main()
