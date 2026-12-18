import csv
import gzip
from pathlib import Path

ROOT = (Path(__file__).resolve().parents[2] / 'work')
TSV_DIR = ROOT / "schema" / "tsv_templates"
RAW_HISEQ_DIR = ROOT / "tcga_raw" / "Hiseq"
RAW_PHENO_DIR = ROOT / "tcga_raw" / "phenotype"
LIFE_DIR = ROOT / "tcga_life"

TCGA_DISEASE_MAP = {
    "ACC": "Adrenocortical carcinoma",
    "BLCA": "Bladder urothelial carcinoma",
    "BRCA": "Breast invasive carcinoma",
    "CESC": "Cervical squamous cell carcinoma and endocervical adenocarcinoma",
    "CHOL": "Cholangiocarcinoma",
    "COAD": "Colon adenocarcinoma",
    "COADREAD": "Colon and rectal adenocarcinoma",
    "DLBC": "Diffuse large B-cell lymphoma",
    "ESCA": "Esophageal carcinoma",
    "GBM": "Glioblastoma multiforme",
    "GBMLGG": "Glioma",
    "HNSC": "Head and neck squamous cell carcinoma",
    "KICH": "Kidney chromophobe",
    "KIRC": "Kidney renal clear cell carcinoma",
    "KIRP": "Kidney renal papillary cell carcinoma",
    "LAML": "Acute myeloid leukemia",
    "LGG": "Brain lower grade glioma",
    "LIHC": "Liver hepatocellular carcinoma",
    "LUAD": "Lung adenocarcinoma",
    "LUNG": "Lung cancer",
    "MESO": "Mesothelioma",
    "OV": "Ovarian serous cystadenocarcinoma",
    "PAAD": "Pancreatic adenocarcinoma",
    "PCPG": "Pheochromocytoma and paraganglioma",
    "PRAD": "Prostate adenocarcinoma",
    "READ": "Rectum adenocarcinoma",
    "SARC": "Sarcoma",
    "STAD": "Stomach adenocarcinoma",
    "THCA": "Thyroid carcinoma",
    "UCEC": "Uterine corpus endometrial carcinoma",
}


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, fieldnames, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_matrix_sample_count(matrix_file: Path):
    if not matrix_file or not matrix_file.exists():
        return ""
    opener = gzip.open if matrix_file.suffix == ".gz" else open
    with opener(matrix_file, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    return len(header) - 1


def get_matrix_file(code: str):
    candidate = RAW_HISEQ_DIR / f"TCGA.{code}.sampleMap_HiSeqV2.gz"
    if candidate.exists():
        return candidate
    fallback = RAW_HISEQ_DIR / f"TCGA.{code}.sampleMap_HiSeq.gz"
    return fallback if fallback.exists() else None


def get_pheno_file(code: str):
    candidate = RAW_PHENO_DIR / f"TCGA.{code}.sampleMap_{code}_clinicalMatrix"
    return candidate if candidate.exists() else None


def add_cohort_if_missing(cohort_rows, existing_ids, code):
    cohort_id = f"COH_TCGA_{code}"
    if cohort_id in existing_ids:
        return
    matrix_file = get_matrix_file(code)
    pheno_file = get_pheno_file(code)
    cohort_rows.append({
        "cohort_id": cohort_id,
        "source_id": "SRC001",
        "accession": f"TCGA-{code}",
        "cohort_name": f"TCGA {code} life-analysis cohort",
        "cohort_type": "tcga_project",
        "disease_name": TCGA_DISEASE_MAP.get(code, code),
        "disease_category": "TCGA",
        "tissue_type": "",
        "organism": "Homo sapiens",
        "platform": "RNA-seq",
        "data_type": "Processed differential expression results",
        "sample_size_total": str(read_matrix_sample_count(matrix_file)) if matrix_file else "",
        "matrix_file_path": str(matrix_file) if matrix_file else "",
        "phenotype_file_path": str(pheno_file) if pheno_file else "",
        "publication_id": "",
        "included_in_analysis": "TRUE",
        "cohort_note": "Added from tcga_life survival-stratified analysis files",
    })
    existing_ids.add(cohort_id)


def add_file_if_missing(file_rows, existing_ids, row):
    if row["file_id"] not in existing_ids:
        file_rows.append(row)
        existing_ids.add(row["file_id"])


def add_comparison_if_missing(comparison_rows, existing_ids, row):
    if row["comparison_id"] not in existing_ids:
        comparison_rows.append(row)
        existing_ids.add(row["comparison_id"])


def main():
    cohort_path = TSV_DIR / "03_cohort_meta.tsv"
    comparison_path = TSV_DIR / "06_comparison_meta.tsv"
    file_path = TSV_DIR / "09_data_file_registry.tsv"

    cohort_rows = read_tsv(cohort_path)
    comparison_rows = read_tsv(comparison_path)
    file_rows = read_tsv(file_path)

    cohort_ids = {row["cohort_id"] for row in cohort_rows}
    comparison_ids = {row["comparison_id"] for row in comparison_rows}
    file_ids = {row["file_id"] for row in file_rows}

    schemes = [
        {
            "name": "mean",
            "dir": LIFE_DIR / "output_mean",
            "summary": LIFE_DIR / "output_mean" / "run_summary_mean.txt",
            "file_suffix": "Mean_vs_Normal_FC_wide.txt",
            "groups": ["Below_Mean_Survival", "Above_Mean_Survival"],
            "group_col": "group",
        },
        {
            "name": "median",
            "dir": LIFE_DIR / "output_median",
            "summary": LIFE_DIR / "output_median" / "run_summary_median.txt",
            "file_suffix": "Median_vs_Normal_FC_wide.txt",
            "groups": ["Short_Survival", "Long_Survival"],
            "group_col": "group",
        },
        {
            "name": "quartile",
            "dir": LIFE_DIR / "output_Q",
            "summary": LIFE_DIR / "output_Q" / "run_summary.txt",
            "file_suffix": "Q_vs_Normal_FC_wide.txt",
            "groups": ["Q1", "Q2", "Q3", "Q4"],
            "group_col": "Q",
        },
    ]

    summary_rows = []

    for scheme in schemes:
        with scheme["summary"].open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            status_rows = list(reader)

        success_rows = [row for row in status_rows if row.get("status") == "success"]
        present_codes = sorted({row["cancer"] for row in success_rows})

        for code in present_codes:
            add_cohort_if_missing(cohort_rows, cohort_ids, code)
            cohort_id = f"COH_TCGA_{code}"
            data_file = scheme["dir"] / f"{code}_{scheme['file_suffix']}"

            add_file_if_missing(file_rows, file_ids, {
                "file_id": f"FIL_TCGA_{code}_LIFE_{scheme['name'].upper()}",
                "cohort_id": cohort_id,
                "comparison_id": "",
                "file_type": f"deg_fc_p_fdr_wide_survival_{scheme['name']}",
                "file_path": str(data_file),
                "file_format": "txt",
                "file_version": "v1",
                "source_note": f"TCGA life-stratified DEG result file using {scheme['name']} survival grouping",
                "generated_by": "tcga_life_pipeline",
                "created_at": "2025-12-24",
            })

            code_groups = [row.get(scheme["group_col"], "") for row in success_rows if row["cancer"] == code]
            for group in scheme["groups"]:
                if group not in code_groups:
                    continue
                add_comparison_if_missing(comparison_rows, comparison_ids, {
                    "comparison_id": f"CMP_TCGA_{code}_SURVIVAL_{group.upper()}_VS_NORMAL_{scheme['name'].upper()}",
                    "cohort_id": cohort_id,
                    "comparison_name": f"{code} {group} vs normal ({scheme['name']} survival grouping)",
                    "comparison_type": "differential_expression",
                    "analysis_level": "survival",
                    "group_a_label": group,
                    "group_b_label": "normal",
                    "group_a_definition": f"survival_group_{scheme['name']} = {group}",
                    "group_b_definition": "sample_type = Solid Tissue Normal",
                    "n_group_a": "",
                    "n_group_b": "",
                    "analysis_method": "",
                    "normalization_method": "",
                    "logfc_cutoff": "",
                    "fdr_cutoff": "",
                    "paired_design": "FALSE",
                    "batch_adjusted": "FALSE",
                    "comparison_status": "completed",
                    "comparison_note": f"Imported from tcga_life {scheme['name']} survival analysis file: {data_file.name}",
                })

            summary_rows.append({
                "scheme": scheme["name"],
                "cancer": code,
                "successful_groups": ",".join(code_groups),
                "file_path": str(data_file),
            })

    write_tsv(cohort_path, list(cohort_rows[0].keys()), cohort_rows)
    write_tsv(comparison_path, list(comparison_rows[0].keys()), comparison_rows)
    write_tsv(file_path, list(file_rows[0].keys()), file_rows)
    write_tsv(TSV_DIR / "11_tcga_life_summary.tsv", ["scheme", "cancer", "successful_groups", "file_path"], summary_rows)


if __name__ == "__main__":
    main()
