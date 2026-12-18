import csv
import gzip
import re
from pathlib import Path

ROOT = (Path(__file__).resolve().parents[2] / 'work')
TSV_DIR = ROOT / "schema" / "tsv_templates"
RAW_HISEQ_DIR = ROOT / "tcga_raw" / "Hiseq"
RAW_PHENO_DIR = ROOT / "tcga_raw" / "phenotype"


def find_processed_dir(root: Path) -> Path:
    for path in root.iterdir():
        if not path.is_dir() or path.name == "tcga_raw":
            continue
        if (path / "BLCA" / "FC_result_BLCA.csv").exists():
            return path
    raise FileNotFoundError("Processed TCGA directory not found")


TCGA_DIR = find_processed_dir(ROOT)

TCGA_DISEASE_MAP = {
    "BLCA": "Bladder urothelial carcinoma",
    "BRCA": "Breast invasive carcinoma",
    "CESC": "Cervical squamous cell carcinoma and endocervical adenocarcinoma",
    "CHOL": "Cholangiocarcinoma",
    "COAD": "Colon adenocarcinoma",
    "COADREAD": "Colon and rectal adenocarcinoma",
    "ESCA": "Esophageal carcinoma",
    "GBM": "Glioblastoma multiforme",
    "GBMLGG": "Glioma",
    "HNSC": "Head and neck squamous cell carcinoma",
    "KICH": "Kidney chromophobe",
    "KIRC": "Kidney renal clear cell carcinoma",
    "KIRP": "Kidney renal papillary cell carcinoma",
    "LIHC": "Liver hepatocellular carcinoma",
    "LUAD": "Lung adenocarcinoma",
    "LUNG": "Lung cancer",
    "LUSC": "Lung squamous cell carcinoma",
    "PAAD": "Pancreatic adenocarcinoma",
    "PCPG": "Pheochromocytoma and paraganglioma",
    "PRAD": "Prostate adenocarcinoma",
    "READ": "Rectum adenocarcinoma",
    "STAD": "Stomach adenocarcinoma",
    "THCA": "Thyroid carcinoma",
    "UCEC": "Uterine corpus endometrial carcinoma",
}


def write_tsv(path: Path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def parse_sample_stats(path: Path):
    stats = {}
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            field = (row.get("Field") or "").strip().strip('"')
            counts_text = (row.get("Counts") or "").strip().strip('"')
            counts_map = {}
            if counts_text:
                for item in counts_text.split(";"):
                    item = item.strip()
                    if not item or ":" not in item:
                        continue
                    label, value = item.split(":", 1)
                    label = label.strip() or "Unknown"
                    try:
                        counts_map[label] = int(value.strip())
                    except ValueError:
                        continue
            stats[field] = counts_map
    return stats


def normalize_label(raw: str) -> str:
    return raw.replace("_", " ").strip()


def slugify(raw: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9]+", "_", raw.strip())
    return cleaned.strip("_").upper() or "UNKNOWN"


def parse_comparisons(fc_file: Path, code: str):
    with fc_file.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
    comparisons = []
    seen = set()
    for column in header[1:]:
        match = re.match(rf"^{re.escape(code)}_FC_(.+)_vs_Normal_(.+)$", column)
        if not match:
            continue
        field_name = match.group(1)
        group_raw = match.group(2)
        key = (field_name, group_raw)
        if key in seen:
            continue
        seen.add(key)
        comparisons.append({
            "field_name": field_name,
            "group_label": normalize_label(group_raw),
            "column_name": column,
        })
    return comparisons


def read_matrix_samples(matrix_file: Path):
    if not matrix_file.exists():
        return []
    opener = gzip.open if matrix_file.suffix == ".gz" else open
    with opener(matrix_file, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    return [item.strip() for item in header[1:] if item.strip()]


def read_phenotype_rows(phenotype_file: Path):
    rows = {}
    if not phenotype_file.exists():
        return rows, []
    with phenotype_file.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames or []
        for row in reader:
            sample_id = (row.get("sampleID") or "").strip()
            if sample_id:
                rows[sample_id] = row
    return rows, fieldnames


def first_nonempty(row, keys):
    for key in keys:
        value = (row.get(key) or "").strip()
        if value:
            return value
    return ""


def normalize_sex(value: str):
    value = value.strip()
    if not value:
        return ""
    lowered = value.lower()
    if lowered in {"female", "male"}:
        return lowered
    return value


def infer_disease_status(sample_type: str):
    lowered = sample_type.lower()
    if "normal" in lowered:
        return "normal"
    if "tumor" in lowered or "tumour" in lowered:
        return "tumor"
    return sample_type


def safe_int_str(value: str):
    value = value.strip()
    if not value:
        return ""
    try:
        return str(int(float(value)))
    except ValueError:
        return value


def parse_group_definition(definition: str):
    if not definition or "=" not in definition:
        return "", ""
    field, value = definition.split("=", 1)
    return field.strip(), value.strip()


def build_attribute_fields(comparison_fields, phenotype_headers):
    preferred = [
        "sample_type", "pathologic_stage", "clinical_stage", "gender", "vital_status",
        "_primary_disease", "_primary_site", "project_code", "histological_type",
        "diagnosis_subtype", "pathologic_T", "pathologic_N", "pathologic_M",
        "person_neoplasm_cancer_status", "PAM50Call_RNAseq", "ER_Status_nature2012",
        "PR_Status_nature2012", "HER2_Final_Status_nature2012",
        "breast_carcinoma_estrogen_receptor_status", "breast_carcinoma_progesterone_receptor_status",
        "lab_proc_her2_neu_immunohistochemistry_receptor_status", "history_of_neoadjuvant_treatment",
    ]
    seen = set()
    fields = []
    for field in list(comparison_fields) + preferred:
        if field in phenotype_headers and field not in seen:
            seen.add(field)
            fields.append(field)
    return fields


def main():
    source_rows = [
        ["SRC001", "TCGA-Xena", "tcga", "https://xenabrowser.net", "Processed TCGA cohorts, phenotype summaries, and differential expression results"],
        ["SRC002", "GEO", "geo", "https://www.ncbi.nlm.nih.gov/geo/", "GEO series cohorts, matrices, grouping files, and differential expression results"],
        ["SRC003", "Literature", "literature", "", "Published cohorts curated from journal articles and supplementary files"],
    ]

    publication_rows = []
    cohort_rows = []
    comparison_rows = []
    comparison_index = []
    file_rows = []
    summary_rows = []
    sample_rows = []
    sample_attribute_rows = []
    comparison_sample_rows = []
    sample_attribute_id = 1

    project_dirs = sorted([path for path in TCGA_DIR.iterdir() if path.is_dir()])
    for project_dir in project_dirs:
        code = project_dir.name
        if code not in TCGA_DISEASE_MAP:
            continue
        disease_name = TCGA_DISEASE_MAP.get(code, code)
        stats_file = project_dir / f"Sample_Stats.csv"
        fc_file = project_dir / f"FC_result_{code}.csv"
        fdr_file = project_dir / f"FDR_result_{code}.csv"
        matrix_file = RAW_HISEQ_DIR / f"TCGA.{code}.sampleMap_HiSeqV2.gz"
        if not matrix_file.exists():
            matrix_file = RAW_HISEQ_DIR / f"TCGA.{code}.sampleMap_HiSeq.gz"
        phenotype_file = RAW_PHENO_DIR / f"TCGA.{code}.sampleMap_{code}_clinicalMatrix"

        stats = parse_sample_stats(stats_file)
        sample_type_counts = stats.get("sample_type", {})
        normal_count = sample_type_counts.get("Solid Tissue Normal", 0)
        sample_total = sum(sample_type_counts.values()) if sample_type_counts else ""

        cohort_id = f"COH_TCGA_{code}"
        cohort_rows.append([
            cohort_id, "SRC001", f"TCGA-{code}", f"TCGA {code} processed cohort", "tcga_project",
            disease_name, "TCGA", "", "Homo sapiens", "RNA-seq", "Processed differential expression results",
            sample_total, str(matrix_file) if matrix_file.exists() else "", str(phenotype_file) if phenotype_file.exists() else "",
            "", "TRUE", "Processed TCGA folder plus linked raw matrix and phenotype files",
        ])

        file_rows.extend([
            [f"FIL_TCGA_{code}_MATRIX", cohort_id, "", "matrix", str(matrix_file) if matrix_file.exists() else "", "gz" if matrix_file.suffix == ".gz" else matrix_file.suffix.lstrip("."), "v1", f"Raw expression matrix file for {code}", "tcga_raw", "2025-06-20"],
            [f"FIL_TCGA_{code}_PHENO", cohort_id, "", "phenotype", str(phenotype_file) if phenotype_file.exists() else "", "tsv", "v1", f"Clinical phenotype file for {code}", "tcga_raw", "2025-06-09"],
            [f"FIL_TCGA_{code}_FC", cohort_id, "", "deg_fc_wide", str(fc_file), "csv", "v1", f"Processed fold-change result file for {code}", "existing_tcga_pipeline", "2025-08-20"],
            [f"FIL_TCGA_{code}_FDR", cohort_id, "", "deg_fdr_wide", str(fdr_file), "csv", "v1", f"Processed FDR result file for {code}", "existing_tcga_pipeline", "2025-08-20"],
            [f"FIL_TCGA_{code}_STATS", cohort_id, "", "sample_stats_summary", str(stats_file), "csv", "v1", f"Sample summary counts by phenotype for {code}", "existing_tcga_pipeline", "2025-08-20"],
        ])

        comparisons = parse_comparisons(fc_file, code)
        for comp in comparisons:
            field_name = comp["field_name"]
            group_label = comp["group_label"]
            n_group_a = stats.get(field_name, {}).get(group_label, "")
            comparison_id = f"CMP_TCGA_{code}_{slugify(field_name)}_{slugify(group_label)}_VS_NORMAL"
            row = [
                comparison_id, cohort_id, f"{code} {group_label} vs normal", "differential_expression", field_name,
                group_label, "normal", f"{field_name} = {group_label}", "sample_type = Solid Tissue Normal",
                n_group_a, normal_count, "", "", "", "", "FALSE", "FALSE", "completed",
                f"Imported from processed TCGA FC/FDR columns: {comp['column_name']}",
            ]
            comparison_rows.append(row)
            comparison_index.append({"comparison_id": comparison_id, "cohort_id": cohort_id, "group_a_definition": row[7], "group_b_definition": row[8]})

        matrix_samples = read_matrix_samples(matrix_file) if matrix_file.exists() else []
        phenotype_rows, phenotype_headers = read_phenotype_rows(phenotype_file) if phenotype_file.exists() else ({}, [])
        overlapping_samples = [sample for sample in matrix_samples if sample in phenotype_rows]
        comparison_fields = sorted({comp["field_name"] for comp in comparisons})
        attribute_fields = build_attribute_fields(comparison_fields, phenotype_headers)

        for sample_name in overlapping_samples:
            row = phenotype_rows[sample_name]
            sample_id = f"SMP_TCGA_{code}_{sample_name}"
            sample_type = first_nonempty(row, ["sample_type"])
            sample_rows.append([
                sample_id,
                cohort_id,
                sample_name,
                sample_type,
                first_nonempty(row, ["patient_id", "bcr_patient_barcode", "_PATIENT"]),
                first_nonempty(row, ["tumor_tissue_site", "_primary_site"]),
                infer_disease_status(sample_type),
                normalize_sex(first_nonempty(row, ["gender", "Gender_nature2012"])),
                safe_int_str(first_nonempty(row, ["age_at_initial_pathologic_diagnosis", "Age_at_Initial_Pathologic_Diagnosis_nature2012"])),
                first_nonempty(row, ["clinical_stage", "pathologic_stage", "AJCC_Stage_nature2012", "Converted_Stage_nature2012"]),
                first_nonempty(row, ["PAM50Call_RNAseq", "diagnosis_subtype", "histological_type", "_primary_disease"]),
                first_nonempty(row, ["history_of_neoadjuvant_treatment", "postoperative_rx_tx", "radiation_therapy"]),
                first_nonempty(row, ["vital_status"]),
                "Matched between tcga_raw matrix and phenotype files",
            ])

            for field in attribute_fields:
                value = (row.get(field) or "").strip()
                if not value:
                    continue
                sample_attribute_rows.append([str(sample_attribute_id), sample_id, field, value, "categorical", "tcga_raw_phenotype"])
                sample_attribute_id += 1

        for comp in comparison_index:
            if comp["cohort_id"] != cohort_id:
                continue
            a_field, a_value = parse_group_definition(comp["group_a_definition"])
            b_field, b_value = parse_group_definition(comp["group_b_definition"])
            for sample_name in overlapping_samples:
                row = phenotype_rows[sample_name]
                sample_id = f"SMP_TCGA_{code}_{sample_name}"
                if a_field and (row.get(a_field) or "").strip() == a_value:
                    comparison_sample_rows.append([comp["comparison_id"], sample_id, a_value, "TRUE"])
                elif b_field and (row.get(b_field) or "").strip() == b_value:
                    comparison_sample_rows.append([comp["comparison_id"], sample_id, "normal", "TRUE"])

        summary_rows.append([
            code, disease_name, sample_total, normal_count, len(comparisons),
            str(fc_file), str(fdr_file), str(stats_file),
        ])

    write_tsv(TSV_DIR / "01_source_meta.tsv", ["source_id", "source_name", "source_type", "source_url", "description"], source_rows)
    write_tsv(TSV_DIR / "02_publication_meta.tsv", ["publication_id", "title", "first_author", "publication_year", "journal", "doi", "pubmed_id", "dataset_note"], publication_rows)
    write_tsv(TSV_DIR / "03_cohort_meta.tsv", ["cohort_id", "source_id", "accession", "cohort_name", "cohort_type", "disease_name", "disease_category", "tissue_type", "organism", "platform", "data_type", "sample_size_total", "matrix_file_path", "phenotype_file_path", "publication_id", "included_in_analysis", "cohort_note"], cohort_rows)
    write_tsv(TSV_DIR / "04_sample_meta.tsv", ["sample_id", "cohort_id", "sample_name_original", "sample_type", "patient_id", "tissue_type", "disease_status", "sex", "age", "clinical_stage", "subtype", "treatment_status", "survival_status", "sample_note"], sample_rows)
    write_tsv(TSV_DIR / "05_sample_attribute.tsv", ["attribute_id", "sample_id", "attribute_name", "attribute_value", "attribute_type", "attribute_source"], sample_attribute_rows)
    write_tsv(TSV_DIR / "06_comparison_meta.tsv", ["comparison_id", "cohort_id", "comparison_name", "comparison_type", "analysis_level", "group_a_label", "group_b_label", "group_a_definition", "group_b_definition", "n_group_a", "n_group_b", "analysis_method", "normalization_method", "logfc_cutoff", "fdr_cutoff", "paired_design", "batch_adjusted", "comparison_status", "comparison_note"], comparison_rows)
    write_tsv(TSV_DIR / "07_comparison_sample_map.tsv", ["comparison_id", "sample_id", "group_label", "included_flag"], comparison_sample_rows)
    write_tsv(TSV_DIR / "08_deg_result.tsv", ["comparison_id", "gene_symbol", "gene_id", "logfc", "p_value", "fdr", "statistic", "avg_expression", "direction", "significant_flag", "rank_score"], [])
    write_tsv(TSV_DIR / "09_data_file_registry.tsv", ["file_id", "cohort_id", "comparison_id", "file_type", "file_path", "file_format", "file_version", "source_note", "generated_by", "created_at"], file_rows)
    write_tsv(TSV_DIR / "10_tcga_processed_summary.tsv", ["project_code", "disease_name", "sample_size_total", "normal_sample_count", "comparison_count", "fc_file_path", "fdr_file_path", "sample_stats_path"], summary_rows)


if __name__ == "__main__":
    main()
