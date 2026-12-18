from pathlib import Path
import csv
import os
from collections import Counter, defaultdict


ROOT = os.path.join(str((Path(__file__).resolve().parents[2] / 'work') / "arrayexpress"), "sdrf", "sdrf_mtab")
IN_DIR = os.path.join(str((Path(__file__).resolve().parents[2] / 'work') / "arrayexpress"), "mtab_filter_results_reviewed")
OUT_DIR = os.path.join(str((Path(__file__).resolve().parents[2] / 'work') / "arrayexpress"), "mtab_filter_results_strict")

csv.field_size_limit(100000000)

ALLOWED_ORGANISMS = {"homo sapiens", "mus musculus"}
ORGANISM_COLUMNS = ["Characteristics[organism]", "Characteristics[Organism]"]

EXCLUDED_TREATMENT_KEYWORDS = [
    "touch",
    "cold",
    "heat",
    "hot",
    "hypoxia",
    "hyperoxia",
    "exercise",
    "fasting",
    "starvation",
    "diet",
    "high fat",
    "hfd",
    "sleep",
    "light",
    "dark",
    "irradiat",
    "radiation",
    "uv",
    "ultraviolet",
    "mechanical",
    "stretch",
    "shear",
    "pressure",
    "osmotic",
    "dehydration",
    "water deprivation",
    "restraint",
    "stress",
    "noise",
    "vibration",
    "microgravity",
    "gravity",
    "wounding",
    "wound",
    "injury",
    "infect",
    "infection",
    "virus",
    "viral",
    "bacteria",
    "bacterial",
    "lipopolysaccharide",
    "lps",
    "cpg",
    "elf18",
]

DRUGISH_HINTS = [
    "inhibitor",
    "agonist",
    "antagonist",
    "antibiotic",
    "compound",
    "drug",
    "dexamethasone",
    "ivermectin",
    "nutlin",
    "succinate",
    "mc903",
    "chir",
    "sb431542",
    "dorsomorphin",
    "r-spondin",
    "hedgehog",
    "tnf",
    "interleukin",
    "il-",
    "ifn",
    "dmso",
    "pbs",
    "vehicle",
    "placebo",
    "retinoic acid",
    "atra",
    "thiolutin",
    "selegiline",
    "emodin",
    "cholesterol",
    "seconeolitsine",
    "zinc",
    "peptide",
]


def normalize(value):
    return " ".join(str(value or "").strip().split())


def split_ids(text):
    return [x for x in normalize(text).split(";") if x]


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


def collect_organisms(sample_ids, metadata):
    organisms = set()
    for sample_id in sample_ids:
        meta = metadata.get(sample_id, {})
        for col in ORGANISM_COLUMNS:
            value = normalize(meta.get(col, "")).lower()
            if value:
                organisms.add(value)
                break
    return organisms


def is_allowed_species(organisms):
    return bool(organisms) and organisms.issubset(ALLOWED_ORGANISMS)


def looks_like_drug_treatment(row):
    matched = normalize(row["matched_columns"]).lower()
    text = " ".join(
        [
            normalize(row["control_values"]).lower(),
            normalize(row["case_values"]).lower(),
            matched,
        ]
    )
    if "compound" in matched or "dose" in matched:
        return True
    return any(hint in text for hint in DRUGISH_HINTS)


def is_excluded_treatment(row):
    text = " ".join(
        [
            normalize(row["control_values"]).lower(),
            normalize(row["case_values"]).lower(),
            normalize(row["matched_columns"]).lower(),
        ]
    )
    return any(hint in text for hint in EXCLUDED_TREATMENT_KEYWORDS)


def review_strict_row(row, metadata):
    reasons = []
    sample_ids = split_ids(row["control_sample_ids"]) + split_ids(row["case_sample_ids"])
    organisms = collect_organisms(sample_ids, metadata)

    if not is_allowed_species(organisms):
        reasons.append("unsupported_species")

    if row["comparison_type"] == "treated_vs_untreated":
        if is_excluded_treatment(row):
            reasons.append("non_drug_stimulus")
        elif not looks_like_drug_treatment(row):
            reasons.append("unclear_treatment_type")

    return reasons, "|".join(sorted(organisms))


def write_tsv(path, rows, fieldnames):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    comparisons_path = os.path.join(IN_DIR, "comparisons_passed_reviewed.tsv")
    summary_path = os.path.join(IN_DIR, "dataset_filter_summary_reviewed.tsv")

    comparison_rows = []
    with open(comparisons_path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            comparison_rows.append(row)

    metadata_cache = {}
    kept_rows = []
    excluded_rows = []
    stats = Counter()

    for row in comparison_rows:
        dataset_id = row["dataset_id"]
        if dataset_id not in metadata_cache:
            metadata_cache[dataset_id] = load_sdrf_metadata(dataset_id)
        reasons, organisms = review_strict_row(row, metadata_cache[dataset_id])
        if reasons:
            flagged = dict(row)
            flagged["organisms"] = organisms
            flagged["strict_review_reasons"] = "|".join(reasons)
            excluded_rows.append(flagged)
            stats["excluded_rows"] += 1
            for reason in reasons:
                stats[reason] += 1
        else:
            kept = dict(row)
            kept["organisms"] = organisms
            kept_rows.append(kept)
            stats["kept_rows"] += 1

    # Remove very large screening/aggregate-style datasets that generate many
    # comparisons or extremely large group sizes and are hard to trust manually.
    dataset_metrics = defaultdict(lambda: {"rows": 0, "max_control": 0, "max_case": 0, "case_values": set()})
    for row in kept_rows:
        metrics = dataset_metrics[row["dataset_id"]]
        metrics["rows"] += 1
        metrics["max_control"] = max(metrics["max_control"], int(row["control_count"]))
        metrics["max_case"] = max(metrics["max_case"], int(row["case_count"]))
        metrics["case_values"].add(row["case_values"])

    flagged_datasets = {
        dataset_id
        for dataset_id, metrics in dataset_metrics.items()
        if metrics["rows"] > 30
        or metrics["max_control"] > 500
        or metrics["max_case"] > 500
        or len(metrics["case_values"]) > 30
    }

    if flagged_datasets:
        second_pass_kept = []
        for row in kept_rows:
            if row["dataset_id"] in flagged_datasets:
                flagged = dict(row)
                flagged["strict_review_reasons"] = "high_throughput_or_aggregate_dataset"
                excluded_rows.append(flagged)
                stats["excluded_rows"] += 1
                stats["high_throughput_or_aggregate_dataset"] += 1
            else:
                second_pass_kept.append(row)
        kept_rows = second_pass_kept

    kept_by_dataset = Counter(row["dataset_id"] for row in kept_rows)
    summary_rows = []
    with open(summary_path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            out = dict(row)
            out["comparison_count_strict"] = str(kept_by_dataset.get(row["dataset_id"], 0))
            out["status_strict"] = "passed" if kept_by_dataset.get(row["dataset_id"], 0) > 0 else "filtered_out"
            summary_rows.append(out)

    write_tsv(
        os.path.join(OUT_DIR, "comparisons_passed_strict.tsv"),
        kept_rows,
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
            "organisms",
        ],
    )
    write_tsv(
        os.path.join(OUT_DIR, "comparisons_excluded_strict.tsv"),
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
            "organisms",
            "strict_review_reasons",
        ],
    )
    write_tsv(
        os.path.join(OUT_DIR, "dataset_filter_summary_strict.tsv"),
        summary_rows,
        [
            "dataset_id",
            "sample_count",
            "status",
            "comparison_count",
            "phenotype_column_count",
            "error",
            "comparison_count_reviewed",
            "status_reviewed",
            "comparison_count_strict",
            "status_strict",
        ],
    )

    print("kept_rows", stats["kept_rows"])
    print("excluded_rows", stats["excluded_rows"])
    for key, value in sorted(stats.items()):
        if key not in {"kept_rows", "excluded_rows"}:
            print(key, value)


if __name__ == "__main__":
    main()
