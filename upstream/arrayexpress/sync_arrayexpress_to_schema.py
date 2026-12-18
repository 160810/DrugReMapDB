from pathlib import Path
import argparse
import csv
import math
import os
import re
from collections import Counter, defaultdict
from datetime import date


ROOT = str((Path(__file__).resolve().parents[2] / 'work') / "arrayexpress")
SCHEMA_DIR = str((Path(__file__).resolve().parents[2] / 'work') / "schema/tsv_templates")
SDRF_DIR = os.path.join(ROOT, "sdrf", "sdrf_mtab")
STRICT_PATH = os.path.join(ROOT, "mtab_filter_results_strict", "comparisons_passed_strict.tsv")
INPUT_MANIFEST_PATH = os.path.join(ROOT, "deg_work", "geo_like_inputs", "mtab_geo_like_input_manifest.tsv")
RUN_LOG_PATH = os.path.join(ROOT, "deg_work", "geo_like_deg_results", "deg_run_log.tsv")
CLASSIFICATION_COMPARISON_PATH = os.path.join(ROOT, "deg_work", "geo_like_deg_results", "mtab_deg_comparison_classification.tsv")
CLASSIFICATION_DATASET_PATH = os.path.join(ROOT, "deg_work", "geo_like_deg_results", "mtab_deg_dataset_classification.tsv")
CLASS_DIR = os.path.join(ROOT, "deg_work", "geo_like_inputs", "class")
DEG_ROOT = os.path.join(ROOT, "deg_work", "geo_like_deg_results")
WIDE_DIR = os.path.join(DEG_ROOT, "dataset_wide_tables")
TODAY = str(date.today())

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
    "vehicle",
    "untreated",
    "baseline",
    "wild type",
    "wildtype",
}

FILE_MAP = {
    "source": os.path.join(SCHEMA_DIR, "01_source_meta.tsv"),
    "publication": os.path.join(SCHEMA_DIR, "02_publication_meta.tsv"),
    "cohort": os.path.join(SCHEMA_DIR, "03_cohort_meta.tsv"),
    "sample": os.path.join(SCHEMA_DIR, "04_sample_meta.tsv"),
    "sample_attribute": os.path.join(SCHEMA_DIR, "05_sample_attribute.tsv"),
    "comparison": os.path.join(SCHEMA_DIR, "06_comparison_meta.tsv"),
    "comparison_sample": os.path.join(SCHEMA_DIR, "07_comparison_sample_map.tsv"),
    "deg": os.path.join(SCHEMA_DIR, "08_deg_result.tsv"),
    "registry": os.path.join(SCHEMA_DIR, "09_data_file_registry.tsv"),
}


def normalize(text):
    return " ".join(str(text or "").strip().split())


def keyify(text):
    return re.sub(r"[^a-z0-9]+", "", normalize(text).lower())


def slug(text, limit=80):
    text = normalize(text).lower()
    text = re.sub(r"[^a-z0-9]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_")
    return text[:limit] or "na"


def read_tsv(path):
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def iter_tsv(path):
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            yield row


def append_rows(path, fieldnames, rows):
    if not rows:
        return 0
    with open(path, "a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        for row in rows:
            writer.writerow(row)
    return len(rows)


def existing_ids(path, key):
    ids = set()
    for row in iter_tsv(path):
        ids.add(row[key])
    return ids


def last_attribute_id(path):
    last = 0
    for row in iter_tsv(path):
        try:
            last = int(row["attribute_id"])
        except Exception:
            continue
    return last


def species_code(organism):
    org = normalize(organism).lower()
    if org == "homo sapiens":
        return "HS"
    if org == "mus musculus":
        return "MM"
    return "OT"


def build_comparison_id(dataset_id, comparison_type, control_values, case_values, organism):
    return "CMP_AE_{species}_{dataset}_{ctype}_{control}_{case}".format(
        species=species_code(organism),
        dataset=dataset_id.replace("-", "_"),
        ctype=slug(comparison_type, 30),
        control=slug(control_values, 60),
        case=slug(case_values, 60),
    )


def build_class_stem(dataset_id, comparison_type, control_values, case_values):
    def local_slug(value):
        value = re.sub(r"[^A-Za-z0-9]+", "_", value).strip("_")
        return value[:60] or "na"

    return "__".join([dataset_id, comparison_type, local_slug(control_values), local_slug(case_values)])


def collect_dataset_state(sdrf_rows):
    disease_vals = set()
    organism_parts = set()
    cell_types = set()
    array_designs = set()
    stages = set()
    for row in sdrf_rows:
        for key, value in row.items():
            low_key = key.lower()
            v = normalize(value)
            if not v:
                continue
            if "disease" in low_key or "infect" in low_key:
                disease_vals.add(v)
            if "organism part" in low_key:
                organism_parts.add(v)
            if "cell type" in low_key or "cell line" in low_key:
                cell_types.add(v)
            if key == "Array Design REF":
                array_designs.add(v)
            if "stage" in low_key:
                stages.add(v)
    return disease_vals, organism_parts, cell_types, array_designs, stages


def collapse_values(values):
    vals = [normalize(v) for v in values if normalize(v)]
    return "|".join(sorted(set(vals)))


def collapse_disease(values):
    cleaned = {normalize(v).lower() for v in values if normalize(v)}
    cleaned = {v for v in cleaned if v not in {"na", "n/a"}}
    if not cleaned:
        return "normal"
    if all(v in NORMAL_LIKE for v in cleaned):
        return "normal"
    return "|".join(sorted(cleaned))


def collapse_treatment(agg):
    treatment_values = []
    for key, values in agg.items():
        low = key.lower()
        if any(token in low for token in ["treatment", "stimulus", "compound", "drug"]):
            treatment_values.extend(values)
    cleaned = [normalize(v) for v in treatment_values if normalize(v)]
    if not cleaned:
        return ""
    low_set = {v.lower() for v in cleaned}
    if all(v in NORMAL_LIKE for v in low_set):
        return "untreated"
    return "|".join(sorted(set(cleaned)))


def sample_type_from_agg(agg):
    for key in ["Characteristics[sample type]", "Material Type", "Characteristics[cell line]"]:
        vals = agg.get(key, [])
        if vals:
            return collapse_values(vals)
    return ""


def tissue_from_agg(agg):
    for key in ["Characteristics[organism part]", "Characteristics[cell type]", "Characteristics[cell line]"]:
        vals = agg.get(key, [])
        if vals:
            return collapse_values(vals)
    return ""


def age_from_agg(agg):
    for key in agg:
        if "age" in key.lower():
            vals = agg.get(key, [])
            if vals:
                return collapse_values(vals)
    return ""


def sex_from_agg(agg):
    for key in agg:
        if "sex" in key.lower():
            vals = agg.get(key, [])
            if vals:
                return collapse_values(vals)
    return ""


def stage_from_agg(agg):
    collected = []
    for key in agg:
        if "stage" in key.lower():
            collected.extend(agg.get(key, []))
    return collapse_values(collected)


def subtype_from_agg(agg):
    for key in ["Characteristics[phenotype]", "Characteristics[subtype]", "Characteristics[cell type]"]:
        vals = agg.get(key, [])
        if vals:
            return collapse_values(vals)
    return ""


def aggregate_sdrf_by_source(sdrf_rows):
    grouped = defaultdict(lambda: defaultdict(set))
    for row in sdrf_rows:
        source = normalize(row.get("Source Name", ""))
        if not source:
            continue
        for key, value in row.items():
            v = normalize(value)
            if v:
                grouped[source][key].add(v)
    return grouped


def make_sample_ids(cohort_id, source_names):
    out = {}
    used = set()
    for source in source_names:
        base = f"SMP_{cohort_id}_{slug(source, 80)}".replace("-", "_")
        candidate = base
        i = 2
        while candidate in used:
            candidate = f"{base}_{i}"
            i += 1
        out[source] = candidate
        used.add(candidate)
    return out


def append_note(base, extra):
    base = normalize(base)
    extra = normalize(extra)
    if not base:
        return extra
    if not extra:
        return base
    return base + "; " + extra


def derive_direction(logfc):
    if logfc > 0:
        return "up"
    if logfc < 0:
        return "down"
    return "flat"


def safe_float(value):
    try:
        if value == "":
            return None
        return float(value)
    except Exception:
        return None


def compute_rank_score(logfc, fdr, p_value):
    score_p = fdr if fdr is not None and fdr > 0 else p_value
    if score_p is None or score_p <= 0:
        score_p = 1e-300
    return abs(logfc) * (-math.log10(score_p))


def relative_schema_path(path):
    return path.replace("\\", "/")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    strict_rows = read_tsv(STRICT_PATH)
    strict_by_class_stem = {}
    for row in strict_rows:
        stem = build_class_stem(row["dataset_id"], row["comparison_type"], row["control_values"], row["case_values"])
        strict_by_class_stem[stem] = row

    input_manifest = {
        row["dataset_id"]: row
        for row in read_tsv(INPUT_MANIFEST_PATH)
        if row["status"] == "prepared"
    }
    completed_datasets = {row["dataset_id"] for row in read_tsv(RUN_LOG_PATH) if row["status"] == "ok"}
    comparison_classes = {
        row["comparison_id"]: row
        for row in read_tsv(CLASSIFICATION_COMPARISON_PATH)
    }
    dataset_classes = {
        row["dataset_id"]: row
        for row in read_tsv(CLASSIFICATION_DATASET_PATH)
    }

    existing_source_ids = existing_ids(FILE_MAP["source"], "source_id")
    existing_cohort_ids = existing_ids(FILE_MAP["cohort"], "cohort_id")
    existing_sample_ids = existing_ids(FILE_MAP["sample"], "sample_id")
    existing_comparison_ids = existing_ids(FILE_MAP["comparison"], "comparison_id")
    existing_file_ids = existing_ids(FILE_MAP["registry"], "file_id")
    next_attribute_id = last_attribute_id(FILE_MAP["sample_attribute"])

    source_rows = []
    if "SRC004" not in existing_source_ids:
        source_rows.append(
            {
                "source_id": "SRC004",
                "source_name": "ArrayExpress",
                "source_type": "arrayexpress",
                "source_url": "https://www.ebi.ac.uk/biostudies/ArrayExpress",
                "description": "ArrayExpress E-MTAB cohorts, SDRF metadata, processed matrices, and differential expression results",
            }
        )

    cohort_rows = []
    sample_rows = []
    sample_attr_rows = []
    comparison_rows = []
    comparison_sample_rows = []
    registry_rows = []
    deg_rows_by_comparison = defaultdict(list)

    counters = Counter()

    for dataset_id in sorted(completed_datasets):
        manifest = input_manifest.get(dataset_id)
        if not manifest:
            continue

        sdrf_path = os.path.join(SDRF_DIR, f"{dataset_id}.sdrf.txt")
        sdrf_rows = read_tsv(sdrf_path)
        grouped = aggregate_sdrf_by_source(sdrf_rows)
        source_names = sorted(grouped.keys())
        if not source_names:
            continue

        comparison_files = sorted(
            f for f in os.listdir(CLASS_DIR) if f.startswith(dataset_id + "__") and f.endswith(".tsv")
        )
        if not comparison_files:
            continue

        first_strict = strict_by_class_stem[os.path.splitext(comparison_files[0])[0]]
        organism = first_strict["organisms"]
        cohort_id = f"COH_AE_{species_code(organism)}_{dataset_id.replace('-', '_')}"
        if cohort_id not in existing_cohort_ids:
            disease_vals, organism_parts, cell_types, array_designs, stages = collect_dataset_state(sdrf_rows)
            dataset_class_labels = dataset_classes.get(dataset_id, {}).get("classification_labels", "")
            successful_rows = [strict_by_class_stem[os.path.splitext(name)[0]] for name in comparison_files]
            disease_names = []
            for row in successful_rows:
                if row["comparison_type"] == "disease_vs_control":
                    disease_names.append(row["case_values"])
            cohort_rows.append(
                {
                    "cohort_id": cohort_id,
                    "source_id": "SRC004",
                    "accession": dataset_id,
                    "cohort_name": f"ArrayExpress {dataset_id} cohort",
                    "cohort_type": "arrayexpress_mtab",
                    "disease_name": collapse_values(disease_names) or collapse_disease(disease_vals) or "/",
                    "disease_category": "ArrayExpress",
                    "tissue_type": collapse_values(organism_parts) or collapse_values(cell_types) or "/",
                    "organism": organism,
                    "platform": collapse_values(array_designs) or ("RNA-seq" if first_strict["technology_category"] == "bulk_rnaseq" else "microarray"),
                    "data_type": "Processed differential expression results",
                    "sample_size_total": str(len(source_names)),
                    "matrix_file_path": relative_schema_path(manifest["expression_path"]),
                    "phenotype_file_path": relative_schema_path(sdrf_path),
                    "publication_id": "",
                    "pubmed_id": "",
                    "doi": "",
                    "included_in_analysis": "TRUE",
                    "cohort_note": f"Integrated from ArrayExpress {dataset_id}; technology={first_strict['technology_category']}; classifications={dataset_class_labels}",
                }
            )
            counters["cohort_rows"] += 1

        sample_ids = make_sample_ids(cohort_id, source_names)
        for source_name in source_names:
            sample_id = sample_ids[source_name]
            if sample_id in existing_sample_ids:
                continue
            agg = grouped[source_name]
            sample_rows.append(
                {
                    "sample_id": sample_id,
                    "cohort_id": cohort_id,
                    "sample_name_original": source_name,
                    "sample_type": sample_type_from_agg(agg),
                    "patient_id": collapse_values(agg.get("Characteristics[individual]", [])) or source_name,
                    "tissue_type": tissue_from_agg(agg),
                    "disease_status": collapse_disease(
                        [v for k, vals in agg.items() if "disease" in k.lower() or "infect" in k.lower() for v in vals]
                    ),
                    "sex": sex_from_agg(agg),
                    "age": age_from_agg(agg),
                    "clinical_stage": stage_from_agg(agg),
                    "subtype": subtype_from_agg(agg),
                    "treatment_status": collapse_treatment(agg),
                    "survival_status": "",
                    "sample_note": "Imported from ArrayExpress SDRF",
                }
            )
            counters["sample_rows"] += 1

            for key, values in sorted(agg.items()):
                low_key = key.lower()
                if any(token in low_key for token in ["protocol ref", "term source ref", "term accession number"]):
                    continue
                if low_key in {
                    "source name",
                    "extract name",
                    "assay name",
                    "labeled extract name",
                    "scan name",
                    "array data file",
                    "comment [arrayexpress ftp file]",
                    "derived array data file",
                    "comment [derived arrayexpress ftp file]",
                }:
                    continue
                next_attribute_id += 1
                attr_type = "categorical"
                if any(tok in low_key for tok in ["age", "count", "dose", "time", "bmi"]):
                    attr_type = "text"
                sample_attr_rows.append(
                    {
                        "attribute_id": str(next_attribute_id),
                        "sample_id": sample_id,
                        "attribute_name": key,
                        "attribute_value": collapse_values(values),
                        "attribute_type": attr_type,
                        "attribute_source": "arrayexpress_sdrf",
                    }
                )
                counters["sample_attribute_rows"] += 1

        for class_file in comparison_files:
            class_stem = os.path.splitext(class_file)[0]
            strict = strict_by_class_stem[class_stem]
            comparison_id = build_comparison_id(
                strict["dataset_id"],
                strict["comparison_type"],
                strict["control_values"],
                strict["case_values"],
                strict["organisms"],
            )
            deg_path = os.path.join(DEG_ROOT, dataset_id, f"{class_stem}_DEG.tsv")
            if not os.path.exists(deg_path):
                continue

            comparison_is_new = comparison_id not in existing_comparison_ids

            if comparison_is_new:
                class_label = comparison_classes.get(class_stem, {}).get("classification", "")
                analysis_method = "welch_t_test"
                normalization_method = "processed_matrix_imported"
                comparison_rows.append(
                    {
                        "comparison_id": comparison_id,
                        "cohort_id": cohort_id,
                        "comparison_name": f"{dataset_id} {strict['case_values']} vs {strict['control_values']}",
                        "comparison_type": "differential_expression",
                        "analysis_level": strict["matched_columns"],
                        "group_a_label": strict["case_values"],
                        "group_b_label": strict["control_values"],
                        "group_a_definition": f"{strict['matched_columns']} = {strict['case_values']}",
                        "group_b_definition": f"{strict['matched_columns']} = {strict['control_values']}",
                        "n_group_a": strict["case_count"],
                        "n_group_b": strict["control_count"],
                        "analysis_method": analysis_method,
                        "normalization_method": normalization_method,
                        "logfc_cutoff": "",
                        "fdr_cutoff": "0.05",
                        "paired_design": "FALSE",
                        "batch_adjusted": "FALSE",
                        "comparison_status": "completed",
                        "comparison_note": f"Imported from ArrayExpress DEG file: {relative_schema_path(deg_path)}; classification={class_label}",
                    }
                )
                counters["comparison_rows"] += 1
                existing_comparison_ids.add(comparison_id)

            if comparison_is_new:
                class_rows = read_tsv(os.path.join(CLASS_DIR, class_file))
                for class_row in class_rows:
                    sample_name = normalize(class_row["sample_id"])
                    sample_id = sample_ids.get(sample_name)
                    if not sample_id:
                        continue
                    label = strict["control_values"] if class_row["group"] == "control" else strict["case_values"]
                    comparison_sample_rows.append(
                        {
                            "comparison_id": comparison_id,
                            "sample_id": sample_id,
                            "group_label": label,
                            "included_flag": "TRUE",
                        }
                    )
                    counters["comparison_sample_rows"] += 1

                with open(deg_path, "r", encoding="utf-8", newline="") as fh:
                    reader = csv.DictReader(fh, delimiter="\t")
                    for row in reader:
                        feature_id = normalize(row.get("feature_id", ""))
                        if not feature_id:
                            continue
                        logfc = safe_float(row.get("log2FC", ""))
                        p_value = safe_float(row.get("P", ""))
                        fdr = safe_float(row.get("FDR", ""))
                        mean_control = safe_float(row.get("mean_control", ""))
                        mean_case = safe_float(row.get("mean_case", ""))
                        avg_expr = None
                        if mean_control is not None and mean_case is not None:
                            avg_expr = (mean_control + mean_case) / 2.0
                        gene_id = feature_id if feature_id.upper().startswith(("ENSG", "ENSMUSG", "ENST", "ENSMUST")) else ""
                        significant = bool(fdr is not None and fdr < 0.05)
                        deg_rows_by_comparison[comparison_id].append(
                            {
                                "comparison_id": comparison_id,
                                "gene_symbol": feature_id,
                                "gene_id": gene_id,
                                "logfc": "" if logfc is None else str(logfc),
                                "p_value": "" if p_value is None else str(p_value),
                                "fdr": "" if fdr is None else str(fdr),
                                "statistic": "",
                                "avg_expression": "" if avg_expr is None else str(avg_expr),
                                "direction": derive_direction(logfc or 0.0),
                                "significant_flag": "TRUE" if significant else "FALSE",
                                "rank_score": "" if logfc is None else str(compute_rank_score(logfc, fdr, p_value)),
                            }
                        )
                        counters["deg_rows"] += 1

            matrix_file_id = f"FIL_AE_{dataset_id.replace('-', '_')}_MATRIX"
            if matrix_file_id not in existing_file_ids:
                registry_rows.append(
                    {
                        "file_id": matrix_file_id,
                        "cohort_id": cohort_id,
                        "comparison_id": "",
                        "file_type": "matrix",
                        "file_path": relative_schema_path(manifest["expression_path"]),
                        "file_format": "tsv.gz",
                        "file_version": "v1",
                        "source_note": f"Prepared expression matrix for {dataset_id}",
                        "generated_by": "arrayexpress_pipeline",
                        "created_at": TODAY,
                    }
                )
                existing_file_ids.add(matrix_file_id)
                counters["registry_rows"] += 1

            sdrf_file_id = f"FIL_AE_{dataset_id.replace('-', '_')}_SDRF"
            if sdrf_file_id not in existing_file_ids:
                registry_rows.append(
                    {
                        "file_id": sdrf_file_id,
                        "cohort_id": cohort_id,
                        "comparison_id": "",
                        "file_type": "phenotype",
                        "file_path": relative_schema_path(sdrf_path),
                        "file_format": "tsv",
                        "file_version": "v1",
                        "source_note": f"SDRF metadata for {dataset_id}",
                        "generated_by": "arrayexpress_pipeline",
                        "created_at": TODAY,
                    }
                )
                existing_file_ids.add(sdrf_file_id)
                counters["registry_rows"] += 1

            wide_deg_path = os.path.join(WIDE_DIR, f"{dataset_id}_DEG_WIDE.tsv")
            wide_file_id = f"FIL_AE_{dataset_id.replace('-', '_')}_DEG_WIDE"
            if os.path.exists(wide_deg_path) and wide_file_id not in existing_file_ids:
                registry_rows.append(
                    {
                        "file_id": wide_file_id,
                        "cohort_id": cohort_id,
                        "comparison_id": "",
                        "file_type": "deg_wide",
                        "file_path": relative_schema_path(wide_deg_path),
                        "file_format": "tsv",
                        "file_version": "v1",
                        "source_note": f"Dataset-wide DEG table for {dataset_id}",
                        "generated_by": "arrayexpress_pipeline",
                        "created_at": TODAY,
                    }
                )
                existing_file_ids.add(wide_file_id)
                counters["registry_rows"] += 1

            cmp_deg_file_id = f"FIL_AE_{dataset_id.replace('-', '_')}_{slug(class_stem, 40)}_DEG"
            if cmp_deg_file_id not in existing_file_ids:
                registry_rows.append(
                    {
                        "file_id": cmp_deg_file_id,
                        "cohort_id": cohort_id,
                        "comparison_id": comparison_id,
                        "file_type": "deg_result",
                        "file_path": relative_schema_path(deg_path),
                        "file_format": "tsv",
                        "file_version": "v1",
                        "source_note": f"Comparison DEG table for {class_stem}",
                        "generated_by": "arrayexpress_pipeline",
                        "created_at": TODAY,
                    }
                )
                existing_file_ids.add(cmp_deg_file_id)
                counters["registry_rows"] += 1

            class_file_id = f"FIL_AE_{dataset_id.replace('-', '_')}_{slug(class_stem, 40)}_CLASS"
            class_path = os.path.join(CLASS_DIR, class_file)
            if class_file_id not in existing_file_ids:
                registry_rows.append(
                    {
                        "file_id": class_file_id,
                        "cohort_id": cohort_id,
                        "comparison_id": comparison_id,
                        "file_type": "class",
                        "file_path": relative_schema_path(class_path),
                        "file_format": "tsv",
                        "file_version": "v1",
                        "source_note": f"Comparison class table for {class_stem}",
                        "generated_by": "arrayexpress_pipeline",
                        "created_at": TODAY,
                    }
                )
                existing_file_ids.add(class_file_id)
                counters["registry_rows"] += 1

    summary = {
        "source_rows": len(source_rows),
        "cohort_rows": len(cohort_rows),
        "sample_rows": len(sample_rows),
        "sample_attribute_rows": len(sample_attr_rows),
        "comparison_rows": len(comparison_rows),
        "comparison_sample_rows": len(comparison_sample_rows),
        "deg_rows": sum(len(v) for v in deg_rows_by_comparison.values()),
        "registry_rows": len(registry_rows),
        "datasets": len(completed_datasets),
        "comparisons": len(deg_rows_by_comparison),
    }

    print("dry_run", args.dry_run)
    for key, value in summary.items():
        print(key, value)

    if args.dry_run:
        return

    append_rows(FILE_MAP["source"], ["source_id", "source_name", "source_type", "source_url", "description"], source_rows)
    append_rows(
        FILE_MAP["cohort"],
        [
            "cohort_id",
            "source_id",
            "accession",
            "cohort_name",
            "cohort_type",
            "disease_name",
            "disease_category",
            "tissue_type",
            "organism",
            "platform",
            "data_type",
            "sample_size_total",
            "matrix_file_path",
            "phenotype_file_path",
            "publication_id",
            "pubmed_id",
            "doi",
            "included_in_analysis",
            "cohort_note",
        ],
        cohort_rows,
    )
    append_rows(
        FILE_MAP["sample"],
        [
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
        ],
        sample_rows,
    )
    append_rows(
        FILE_MAP["sample_attribute"],
        ["attribute_id", "sample_id", "attribute_name", "attribute_value", "attribute_type", "attribute_source"],
        sample_attr_rows,
    )
    append_rows(
        FILE_MAP["comparison"],
        [
            "comparison_id",
            "cohort_id",
            "comparison_name",
            "comparison_type",
            "analysis_level",
            "group_a_label",
            "group_b_label",
            "group_a_definition",
            "group_b_definition",
            "n_group_a",
            "n_group_b",
            "analysis_method",
            "normalization_method",
            "logfc_cutoff",
            "fdr_cutoff",
            "paired_design",
            "batch_adjusted",
            "comparison_status",
            "comparison_note",
        ],
        comparison_rows,
    )
    append_rows(
        FILE_MAP["comparison_sample"],
        ["comparison_id", "sample_id", "group_label", "included_flag"],
        comparison_sample_rows,
    )

    deg_fieldnames = [
        "comparison_id",
        "gene_symbol",
        "gene_id",
        "logfc",
        "p_value",
        "fdr",
        "statistic",
        "avg_expression",
        "direction",
        "significant_flag",
        "rank_score",
    ]
    deg_path = FILE_MAP["deg"]
    with open(deg_path, "a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=deg_fieldnames, delimiter="\t")
        for comparison_id in sorted(deg_rows_by_comparison):
            for row in deg_rows_by_comparison[comparison_id]:
                writer.writerow(row)

    append_rows(
        FILE_MAP["registry"],
        [
            "file_id",
            "cohort_id",
            "comparison_id",
            "file_type",
            "file_path",
            "file_format",
            "file_version",
            "source_note",
            "generated_by",
            "created_at",
        ],
        registry_rows,
    )

    print("write_complete", True)


if __name__ == "__main__":
    main()
