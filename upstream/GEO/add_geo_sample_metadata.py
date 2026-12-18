from __future__ import annotations

import csv
import gzip
import re
import shutil
from collections import defaultdict
from datetime import datetime
from pathlib import Path


ROOT = (Path(__file__).resolve().parents[2] / 'work')
SCHEMA_DIR = ROOT / "schema" / "tsv_templates"
GEO_DIR = ROOT / "GEO" / "geo_data"

SAMPLE_PATH = SCHEMA_DIR / "04_sample_meta.tsv"
ATTRIBUTE_PATH = SCHEMA_DIR / "05_sample_attribute.tsv"
MAP_PATH = SCHEMA_DIR / "07_comparison_sample_map.tsv"
COHORT_PATH = SCHEMA_DIR / "03_cohort_meta.tsv"
COMPARISON_PATH = SCHEMA_DIR / "06_comparison_meta.tsv"

SAMPLE_HEADER = [
    "sample_id",
    "cohort_id",
    "sample_name_original",
    "sample_type",
    "patient_id",
    "tissue_type",
    "disease_status",
    "sex",
    "age",
    "clinical_stage",
    "subtype",
    "treatment_status",
    "survival_status",
    "sample_note",
]

ATTRIBUTE_HEADER = [
    "attribute_id",
    "sample_id",
    "attribute_name",
    "attribute_value",
    "attribute_type",
    "attribute_source",
]

MAP_HEADER = ["comparison_id", "sample_id", "group_label", "included_flag"]

SELECTED_SAMPLE_FIELDS = {
    "Sample_title",
    "Sample_source_name_ch1",
    "Sample_organism_ch1",
    "Sample_characteristics_ch1",
    "Sample_molecule_ch1",
    "Sample_platform_id",
}


def sanitize_token(value: object) -> str:
    text = str(value or "").strip()
    text = re.sub(r"\s+", "_", text)
    text = re.sub(r"[^A-Za-z0-9._+=-]+", "_", text)
    return text.strip("_") or "NA"


def normalize_compare(value: object) -> str:
    text = str(value or "").strip().strip('"')
    text = re.sub(r"\s+", "_", text)
    text = re.sub(r"[^A-Za-z0-9._+=-]+", "_", text)
    return text.strip("_").casefold()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, header: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in header})


def backup(path: Path, stamp: str) -> Path:
    backup_path = path.with_name(f"{path.name}.backup_before_geo_samples_{stamp}")
    shutil.copy2(path, backup_path)
    return backup_path


def parse_series_matrix_metadata(path: Path) -> dict[str, dict[str, list[str]]]:
    if not path.exists():
        return {}

    opener = gzip.open if path.suffix == ".gz" else open
    sample_order: list[str] = []
    per_sample: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))

    with opener(path, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line == "!series_matrix_table_begin":
                break
            if not line.startswith("!Sample_"):
                continue

            parts = next(csv.reader([line], delimiter="\t"))
            key = parts[0].lstrip("!")
            values = [value.strip().strip('"') for value in parts[1:]]

            if key == "Sample_geo_accession":
                sample_order = values
                for gsm in sample_order:
                    per_sample[gsm]["Sample_geo_accession"].append(gsm)
                continue

            if key not in SELECTED_SAMPLE_FIELDS:
                continue
            if not sample_order or len(values) != len(sample_order):
                continue

            for gsm, value in zip(sample_order, values):
                if value:
                    per_sample[gsm][key].append(value)

    return per_sample


def read_class_table(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = []
        for row in reader:
            rows.append({str(key or "").strip(): str(value or "").strip().strip('"') for key, value in row.items()})
        return rows


def parse_output_headers(path: Path) -> list[str]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    return [col.removeprefix("log2FC__") for col in header if col.startswith("log2FC__")]


def parse_comparison_raw(comp_raw: str) -> tuple[list[str], str, str]:
    parts = comp_raw.split("__")
    vs_idx = next((i for i, part in enumerate(parts) if "_vs_" in part), len(parts) - 1)
    left, right = (parts[vs_idx].split("_vs_", 1) if "_vs_" in parts[vs_idx] else (parts[vs_idx], ""))

    context: list[str] = []
    loose_group_prefix: list[str] = []
    for part in parts[:vs_idx]:
        if part == "overall" or "=" in part:
            context.append(part)
        elif part:
            # Some GEO labels contain "__"; the previous integration script treated
            # those pieces as context in comparison_meta, but for sample mapping they
            # are part of the case label.
            loose_group_prefix.append(part)

    group_a = "__".join([*loose_group_prefix, left]) if loose_group_prefix else left
    group_b_parts = [right, *parts[vs_idx + 1 :]]
    group_b = "__".join([part for part in group_b_parts if part])
    return context, group_a, group_b


def context_matches(row: dict[str, str], context_parts: list[str]) -> bool:
    for part in context_parts:
        if not part or part == "overall":
            continue
        if "=" in part:
            key, value = part.split("=", 1)
            if normalize_compare(row.get(key, "")) != normalize_compare(value):
                return False
        else:
            # Older output headers may carry a context token without an explicit key.
            values = {normalize_compare(v) for k, v in row.items() if k not in {"samples", "control", "treat"}}
            if values and normalize_compare(part) not in values:
                return False
    return True


def label_matches(sample_label: str, comparison_label: str) -> bool:
    sample_norm = normalize_compare(sample_label)
    comp_norm = normalize_compare(comparison_label)
    if not sample_norm or not comp_norm:
        return False
    truth_aliases = {
        "true": {"true", "t", "yes", "y", "1"},
        "false": {"false", "f", "no", "n", "0"},
    }
    if comp_norm in truth_aliases and sample_norm in truth_aliases[comp_norm]:
        return True
    return sample_norm == comp_norm


def sample_group_for_comparison(row: dict[str, str], group_a: str, group_b: str) -> str:
    control = row.get("control", "")
    treat = row.get("treat", "")
    for key, value in row.items():
        if key == "samples":
            continue
        if label_matches(value, group_a):
            return "group_a"
        if label_matches(value, group_b):
            return "group_b"
    if treat and label_matches(treat, group_a):
        return "group_a"
    if control and label_matches(control, group_a):
        return "group_a"
    if treat and label_matches(treat, group_b):
        return "group_b"
    if control and label_matches(control, group_b):
        return "group_b"
    return ""


def sample_id(prefix: str, gse: str, gsm: str) -> str:
    return f"SMP_GEO_{prefix}_{sanitize_token(gse)}_{sanitize_token(gsm)}"


def comparison_id(prefix: str, gse: str, folder_tag: str, comp_raw: str) -> str:
    return f"CMP_GEO_{prefix}_{sanitize_token(gse)}_{sanitize_token(folder_tag)}_{sanitize_token(comp_raw)}"


def class_path_for_run(prefix_dir: Path, gse: str, folder_tag: str, recursive: bool) -> Path:
    filename = f"{gse}_series_matrix_sample_class_table.txt"
    if recursive:
        return prefix_dir / folder_tag / filename
    return prefix_dir / filename


def build_geo_rows() -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], dict[str, int]]:
    cohorts = {row["cohort_id"]: row for row in read_tsv(COHORT_PATH)}
    comparison_rows = read_tsv(COMPARISON_PATH)
    existing_comparisons = {row["comparison_id"] for row in comparison_rows}
    comparison_labels = {
        row["comparison_id"]: (row.get("group_a_label", ""), row.get("group_b_label", ""))
        for row in comparison_rows
    }

    species_jobs = [
        {
            "prefix": "HS",
            "root": GEO_DIR / "Homo_sapians",
            "run_log": GEO_DIR / "Homo_sapians" / "deg_results" / "deg_run_log.tsv",
            "recursive_class": True,
        },
        {
            "prefix": "MM",
            "root": GEO_DIR / "Mus_musculus",
            "run_log": GEO_DIR / "Mus_musculus" / "deg_results" / "deg_run_log.tsv",
            "recursive_class": False,
        },
    ]

    sample_rows_by_id: dict[str, dict[str, str]] = {}
    attribute_keys: set[tuple[str, str, str, str]] = set()
    attribute_rows: list[dict[str, str]] = []
    map_keys: set[tuple[str, str]] = set()
    map_rows: list[dict[str, str]] = []
    stats = defaultdict(int)

    for job in species_jobs:
        prefix = job["prefix"]
        root = job["root"]
        run_log = job["run_log"]
        class_root = root / "class"
        expression_root = root / "expression"
        recursive_class = bool(job["recursive_class"])

        runs = [row for row in read_tsv(run_log) if row.get("Status") == "OK"]
        for run in runs:
            gse = run["GSE"]
            folder_tag = run.get("ClassFolder") or run.get("CategoryFolder") or ""
            cohort_id = f"COH_GEO_{prefix}_{sanitize_token(gse)}"
            if cohort_id not in cohorts:
                stats["missing_cohort"] += 1
                continue

            class_path = class_path_for_run(class_root, gse, folder_tag, recursive_class)
            if not class_path.exists():
                stats["missing_class_file"] += 1
                continue

            class_rows = read_class_table(class_path)
            matrix_meta = parse_series_matrix_metadata(expression_root / f"{gse}_series_matrix.txt.gz")
            cohort = cohorts[cohort_id]

            for class_row in class_rows:
                gsm = (class_row.get("samples") or "").strip()
                if not gsm:
                    continue
                sid = sample_id(prefix, gse, gsm)
                control = (class_row.get("control") or "").strip()
                treat = (class_row.get("treat") or "").strip()
                sample_label = treat or control or ""

                if sid not in sample_rows_by_id:
                    sample_rows_by_id[sid] = {
                        "sample_id": sid,
                        "cohort_id": cohort_id,
                        "sample_name_original": gsm,
                        "sample_type": sample_label,
                        "patient_id": "",
                        "tissue_type": cohort.get("tissue_type", ""),
                        "disease_status": sample_label,
                        "sex": "",
                        "age": "",
                        "clinical_stage": "",
                        "subtype": "",
                        "treatment_status": treat,
                        "survival_status": "",
                        "sample_note": f"Imported from GEO class table: {class_path}",
                    }

                for key, value in class_row.items():
                    value = str(value or "").strip()
                    if not value:
                        continue
                    attr_key = (sid, f"class_{key}", value, "geo_class_curation")
                    if attr_key not in attribute_keys:
                        attribute_keys.add(attr_key)
                        attribute_rows.append(
                            {
                                "sample_id": sid,
                                "attribute_name": f"class_{key}",
                                "attribute_value": value,
                                "attribute_type": "categorical" if key in {"control", "treat"} else "metadata",
                                "attribute_source": "geo_class_curation",
                            }
                        )

                for key, values in matrix_meta.get(gsm, {}).items():
                    for value in values:
                        value = str(value or "").strip()
                        if not value:
                            continue
                        attr_name = key
                        attr_key = (sid, attr_name, value, "geo_series_matrix")
                        if attr_key not in attribute_keys:
                            attribute_keys.add(attr_key)
                            attribute_rows.append(
                                {
                                    "sample_id": sid,
                                    "attribute_name": attr_name,
                                    "attribute_value": value,
                                    "attribute_type": "metadata",
                                    "attribute_source": "geo_series_matrix",
                                }
                            )

            output = Path(str(run.get("Output", "")).replace("/", "\\"))
            if not output.exists():
                output = Path(str(run.get("Output", "")))
            for comp_raw in parse_output_headers(output):
                cid = comparison_id(prefix, gse, folder_tag, comp_raw)
                if cid not in existing_comparisons:
                    stats["comparison_not_in_schema"] += 1
                    continue
                context, group_a, group_b = parse_comparison_raw(comp_raw)
                for class_row in class_rows:
                    if not context_matches(class_row, context):
                        continue
                    group = sample_group_for_comparison(class_row, group_a, group_b)
                    if not group:
                        continue
                    group_a_label, group_b_label = comparison_labels.get(cid, (group_a, group_b))
                    output_group = group_a_label if group == "group_a" else group_b_label
                    gsm = (class_row.get("samples") or "").strip()
                    sid = sample_id(prefix, gse, gsm)
                    key = (cid, sid)
                    if key in map_keys:
                        continue
                    map_keys.add(key)
                    map_rows.append(
                        {
                            "comparison_id": cid,
                            "sample_id": sid,
                            "group_label": output_group,
                            "included_flag": "TRUE",
                        }
                    )

    stats["geo_sample_rows"] = len(sample_rows_by_id)
    stats["geo_attribute_rows"] = len(attribute_rows)
    stats["geo_map_rows"] = len(map_rows)
    return list(sample_rows_by_id.values()), attribute_rows, map_rows, dict(stats)


def next_attribute_id(rows: list[dict[str, str]]) -> int:
    max_id = 0
    for row in rows:
        try:
            max_id = max(max_id, int(row.get("attribute_id", "") or 0))
        except ValueError:
            continue
    return max_id + 1


def main() -> None:
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backups = [backup(path, stamp) for path in [SAMPLE_PATH, ATTRIBUTE_PATH, MAP_PATH]]

    sample_existing = [row for row in read_tsv(SAMPLE_PATH) if not row.get("sample_id", "").startswith("SMP_GEO_")]
    attribute_existing_all = read_tsv(ATTRIBUTE_PATH)
    geo_sample_ids_old = {
        row.get("sample_id", "")
        for row in read_tsv(SAMPLE_PATH)
        if row.get("sample_id", "").startswith("SMP_GEO_")
    }
    attribute_existing = [
        row
        for row in attribute_existing_all
        if not row.get("sample_id", "").startswith("SMP_GEO_") and row.get("sample_id", "") not in geo_sample_ids_old
    ]
    map_existing = [row for row in read_tsv(MAP_PATH) if not row.get("comparison_id", "").startswith("CMP_GEO_")]

    geo_samples, geo_attributes, geo_maps, stats = build_geo_rows()

    attr_id = next_attribute_id(attribute_existing)
    for row in geo_attributes:
        row["attribute_id"] = str(attr_id)
        attr_id += 1

    write_tsv(SAMPLE_PATH, SAMPLE_HEADER, sample_existing + geo_samples)
    write_tsv(ATTRIBUTE_PATH, ATTRIBUTE_HEADER, attribute_existing + geo_attributes)
    write_tsv(MAP_PATH, MAP_HEADER, map_existing + geo_maps)

    print("Backups:")
    for path in backups:
        print(f"  {path}")
    print("GEO rows added:")
    for key in sorted(stats):
        print(f"  {key}: {stats[key]}")
    print(f"04 total rows: {len(sample_existing) + len(geo_samples)}")
    print(f"05 total rows: {len(attribute_existing) + len(geo_attributes)}")
    print(f"07 total rows: {len(map_existing) + len(geo_maps)}")


if __name__ == "__main__":
    main()
