from pathlib import Path
import csv
import json
import os
import re
from collections import Counter, defaultdict


ROOT = os.path.join(str((Path(__file__).resolve().parents[2] / 'work') / "arrayexpress"), "sdrf", "sdrf_mtab")
OUT_DIR = os.path.join(str((Path(__file__).resolve().parents[2] / 'work') / "arrayexpress"), "mtab_filter_results")


EMPTY_VALUES = {
    "",
    "na",
    "n/a",
    "not applicable",
    "not available",
    "unknown",
    "missing",
    "null",
    "nil",
    "-",
    "--",
}

NORMAL_KEYWORDS = [
    "normal",
    "healthy",
    "control",
    "adjacent normal",
    "non tumor",
    "non-tumor",
    "non tumour",
    "non-tumour",
    "benign",
    "unaffected",
    "no disease",
    "disease free",
    "disease-free",
]

DISEASE_CONTROL_KEYWORDS = [
    "none",
    "absent",
    "negative",
    "normal",
    "healthy",
    "control",
    "unaffected",
    "adjacent normal",
    "no disease",
    "non diseased",
    "disease free",
    "disease-free",
]

DISEASE_KEYWORDS = [
    "disease",
    "cancer",
    "carcinoma",
    "tumor",
    "tumour",
    "adenoma",
    "leukemia",
    "lymphoma",
    "myeloma",
    "melanoma",
    "glioma",
    "sarcoma",
    "fibrosis",
    "cirrhosis",
    "injury",
    "injured",
    "infection",
    "infected",
    "diabetes",
    "obesity",
    "syndrome",
    "colitis",
    "arthritis",
    "asthma",
    "stroke",
    "sepsis",
    "dystrophy",
    "degeneration",
    "dysplasia",
    "lesion",
    "metast",
    "polyp",
    "failure",
    "neoplasm",
]

TREATMENT_CONTROL_KEYWORDS = [
    "none",
    "control",
    "untreated",
    "un-treated",
    "vehicle",
    "placebo",
    "mock",
    "baseline",
    "before treatment",
    "before-treatment",
    "pre treatment",
    "pre-treatment",
    "no treatment",
    "no drug",
    "without drug",
    "without treatment",
    "not treated",
    "saline",
    "pbs",
    "dmso",
    "water",
    "ethanol",
]

TREATMENT_COLUMN_PATTERNS = [
    "treatment",
    "compound",
    "drug",
    "stimulus",
    "dose",
    "exposure",
    "therapy",
    "therapeutic",
    "medication",
    "intervention",
    "rna interference",
    "rnai",
    "sirna",
    "shrna",
]

DISEASE_COLUMN_PATTERNS = [
    "disease",
    "clinical information",
    "diagnosis",
    "disease state",
    "disease staging",
    "tumor",
    "tumour",
    "injury",
    "infect",
]

SAMPLE_KEY_COLUMNS = [
    "Source Name",
    "Comment[BioSD_SAMPLE]",
    "Comment[ENA_SAMPLE]",
    "Sample Name",
    "Extract Name",
    "Assay Name",
    "Scan Name",
]


def normalize_text(value):
    if value is None:
        return ""
    value = str(value).strip()
    value = re.sub(r"\s+", " ", value)
    return value


def canonical_value(value):
    value = normalize_text(value).lower()
    return value


def is_empty(value):
    return canonical_value(value) in EMPTY_VALUES


def contains_keyword(text, keywords):
    text = canonical_value(text)
    for keyword in keywords:
        pattern = r"(?<![a-z0-9])" + re.escape(keyword) + r"(?![a-z0-9])"
        if re.search(pattern, text):
            return True
    return False


def is_numeric_zero(text):
    text = canonical_value(text)
    text = text.replace(",", "")
    match = re.fullmatch(r"[-+]?\d+(\.\d+)?([ ]?(mg|ug|ng|g|nm|um|mm|pm|nmol|umol|mmol|%)\/?[a-z]*)?", text)
    if not match:
        return False
    try:
        number = float(re.match(r"[-+]?\d+(\.\d+)?", text).group(0))
        return number == 0
    except Exception:
        return False


def collect_metadata(row, header):
    metadata = {}
    for column in header:
        if column.startswith("Characteristics[") or column.startswith("Factor Value["):
            value = normalize_text(row.get(column, ""))
            if not is_empty(value):
                metadata[column] = value
    return metadata


def sample_key(row):
    for column in SAMPLE_KEY_COLUMNS:
        value = normalize_text(row.get(column, ""))
        if value:
            return f"{column}:{value}"
    return ""


def merge_sample_metadata(target, metadata):
    for column, value in metadata.items():
        if column not in target:
            target[column] = value


def classify_disease_value(value):
    value_norm = canonical_value(value)
    if not value_norm:
        return "unknown"
    if value_norm in {"none", "absent"}:
        return "control"
    if contains_keyword(value_norm, NORMAL_KEYWORDS) or contains_keyword(value_norm, DISEASE_CONTROL_KEYWORDS):
        return "control"
    if contains_keyword(value_norm, DISEASE_KEYWORDS):
        return "disease"
    return "other"


def classify_treatment_value(value):
    value_norm = canonical_value(value)
    if not value_norm:
        return "unknown"
    if is_numeric_zero(value_norm):
        return "control"
    if contains_keyword(value_norm, TREATMENT_CONTROL_KEYWORDS):
        return "control"
    return "treated"


def looks_like_disease_column(column_name):
    text = canonical_value(column_name)
    return any(pattern in text for pattern in DISEASE_COLUMN_PATTERNS)


def looks_like_treatment_column(column_name):
    text = canonical_value(column_name)
    return any(pattern in text for pattern in TREATMENT_COLUMN_PATTERNS)


def find_comparisons(dataset_id, samples):
    value_to_samples = defaultdict(lambda: defaultdict(list))
    for sample_id, metadata in samples.items():
        for column, value in metadata.items():
            value_to_samples[column][value].append(sample_id)

    phenotype_rows = []
    passed_comparisons = []

    for column, groups in value_to_samples.items():
        qualified_groups = {value: sorted(set(ids)) for value, ids in groups.items() if len(set(ids)) >= 3}
        if len(qualified_groups) >= 2:
            for value, ids in sorted(qualified_groups.items(), key=lambda item: (-len(item[1]), item[0].lower())):
                phenotype_rows.append(
                    {
                        "dataset_id": dataset_id,
                        "column": column,
                        "value": value,
                        "sample_count": len(ids),
                        "sample_ids": ";".join(ids),
                    }
                )

        if looks_like_disease_column(column):
            controls = []
            cases = []
            others = []
            for value, ids in qualified_groups.items():
                label = classify_disease_value(value)
                if label == "control":
                    controls.append((value, ids))
                elif label in {"disease", "other"}:
                    cases.append((value, ids))
                else:
                    others.append((value, ids))

            if controls and cases:
                control_total = sum(len(ids) for _, ids in controls)
                if control_total >= 3:
                    for case_value, case_ids in cases:
                        if len(case_ids) >= 3:
                            passed_comparisons.append(
                                {
                                    "dataset_id": dataset_id,
                                    "comparison_type": "disease_vs_control",
                                    "column": column,
                                    "control_values": "|".join(value for value, _ in controls),
                                    "case_values": case_value,
                                    "control_count": control_total,
                                    "case_count": len(case_ids),
                                    "control_sample_ids": ";".join(sorted({sid for _, ids in controls for sid in ids})),
                                    "case_sample_ids": ";".join(case_ids),
                                }
                            )

        if looks_like_treatment_column(column):
            controls = []
            treated = []
            for value, ids in qualified_groups.items():
                label = classify_treatment_value(value)
                if label == "control":
                    controls.append((value, ids))
                elif label == "treated":
                    treated.append((value, ids))

            if controls and treated:
                control_total = sum(len(ids) for _, ids in controls)
                if control_total >= 3:
                    for treated_value, treated_ids in treated:
                        if len(treated_ids) >= 3:
                            passed_comparisons.append(
                                {
                                    "dataset_id": dataset_id,
                                    "comparison_type": "treated_vs_untreated",
                                    "column": column,
                                    "control_values": "|".join(value for value, _ in controls),
                                    "case_values": treated_value,
                                    "control_count": control_total,
                                    "case_count": len(treated_ids),
                                    "control_sample_ids": ";".join(sorted({sid for _, ids in controls for sid in ids})),
                                    "case_sample_ids": ";".join(treated_ids),
                                }
                            )

    return phenotype_rows, passed_comparisons


def write_tsv(path, rows, fieldnames):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def deduplicate_comparisons(comparison_rows):
    grouped = {}
    for row in comparison_rows:
        key = (
            row["dataset_id"],
            row["comparison_type"],
            row["control_values"],
            row["case_values"],
            row["control_sample_ids"],
            row["case_sample_ids"],
        )
        if key not in grouped:
            grouped[key] = {
                "dataset_id": row["dataset_id"],
                "comparison_type": row["comparison_type"],
                "control_values": row["control_values"],
                "case_values": row["case_values"],
                "control_count": row["control_count"],
                "case_count": row["case_count"],
                "control_sample_ids": row["control_sample_ids"],
                "case_sample_ids": row["case_sample_ids"],
                "matched_columns": [],
            }
        grouped[key]["matched_columns"].append(row["column"])

    deduped_rows = []
    for row in grouped.values():
        row["matched_columns"] = "|".join(sorted(set(row["matched_columns"])))
        deduped_rows.append(row)

    deduped_rows.sort(
        key=lambda row: (
            row["dataset_id"],
            row["comparison_type"],
            row["control_values"],
            row["case_values"],
            row["matched_columns"],
        )
    )
    return deduped_rows


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    dataset_summaries = []
    phenotype_rows = []
    comparison_rows = []
    stats = Counter()

    filenames = sorted(
        filename
        for filename in os.listdir(ROOT)
        if filename.startswith("E-MTAB-") and filename.endswith(".sdrf.txt")
    )

    for index, filename in enumerate(filenames, start=1):
        dataset_id = filename.replace(".sdrf.txt", "")
        path = os.path.join(ROOT, filename)
        stats["datasets_seen"] += 1

        try:
            with open(path, "r", encoding="utf-8", errors="replace", newline="") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                header = reader.fieldnames or []
                samples = {}
                for row in reader:
                    key = sample_key(row)
                    if not key:
                        continue
                    metadata = collect_metadata(row, header)
                    if key not in samples:
                        samples[key] = {}
                    merge_sample_metadata(samples[key], metadata)
        except Exception as exc:
            stats["datasets_failed"] += 1
            dataset_summaries.append(
                {
                    "dataset_id": dataset_id,
                    "sample_count": 0,
                    "status": "failed",
                    "comparison_count": 0,
                    "phenotype_column_count": 0,
                    "error": str(exc),
                }
            )
            continue

        unique_sample_count = len(samples)
        if unique_sample_count == 0:
            stats["datasets_empty"] += 1
            dataset_summaries.append(
                {
                    "dataset_id": dataset_id,
                    "sample_count": 0,
                    "status": "empty",
                    "comparison_count": 0,
                    "phenotype_column_count": 0,
                    "error": "",
                }
            )
            continue

        local_phenotypes, local_comparisons = find_comparisons(dataset_id, samples)
        phenotype_rows.extend(local_phenotypes)
        comparison_rows.extend(local_comparisons)

        if local_comparisons:
            stats["datasets_passed"] += 1
            status = "passed"
        else:
            stats["datasets_filtered_out"] += 1
            status = "filtered_out"

        dataset_summaries.append(
            {
                "dataset_id": dataset_id,
                "sample_count": unique_sample_count,
                "status": status,
                "comparison_count": len(local_comparisons),
                "phenotype_column_count": len({row["column"] for row in local_phenotypes}),
                "error": "",
            }
        )

        if index % 500 == 0:
            print(f"processed {index} / {len(filenames)}")

    comparison_rows.sort(key=lambda row: (row["dataset_id"], row["comparison_type"], row["column"], row["case_values"]))
    phenotype_rows.sort(key=lambda row: (row["dataset_id"], row["column"], -int(row["sample_count"]), row["value"]))
    dataset_summaries.sort(key=lambda row: row["dataset_id"])
    deduped_comparison_rows = deduplicate_comparisons(comparison_rows)

    write_tsv(
        os.path.join(OUT_DIR, "dataset_filter_summary.tsv"),
        dataset_summaries,
        ["dataset_id", "sample_count", "status", "comparison_count", "phenotype_column_count", "error"],
    )
    write_tsv(
        os.path.join(OUT_DIR, "comparisons_passed.tsv"),
        comparison_rows,
        [
            "dataset_id",
            "comparison_type",
            "column",
            "control_values",
            "case_values",
            "control_count",
            "case_count",
            "control_sample_ids",
            "case_sample_ids",
        ],
    )
    write_tsv(
        os.path.join(OUT_DIR, "phenotype_groups.tsv"),
        phenotype_rows,
        ["dataset_id", "column", "value", "sample_count", "sample_ids"],
    )
    write_tsv(
        os.path.join(OUT_DIR, "comparisons_passed_deduplicated.tsv"),
        deduped_comparison_rows,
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

    with open(os.path.join(OUT_DIR, "processing_stats.json"), "w", encoding="utf-8") as fh:
        payload = dict(stats)
        payload["comparison_rows"] = len(comparison_rows)
        payload["comparison_rows_deduplicated"] = len(deduped_comparison_rows)
        payload["phenotype_group_rows"] = len(phenotype_rows)
        json.dump(payload, fh, ensure_ascii=False, indent=2)

    print(json.dumps(payload, ensure_ascii=False))


if __name__ == "__main__":
    main()
