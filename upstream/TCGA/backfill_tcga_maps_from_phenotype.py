from __future__ import annotations

import csv
import re
import shutil
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path


ROOT = (Path(__file__).resolve().parents[2] / 'work')
TSV_DIR = ROOT / "schema" / "tsv_templates"
COHORT_PATH = TSV_DIR / "03_cohort_meta.tsv"
SAMPLE_PATH = TSV_DIR / "04_sample_meta.tsv"
COMPARISON_PATH = TSV_DIR / "06_comparison_meta.tsv"
MAP_PATH = TSV_DIR / "07_comparison_sample_map.tsv"
REPORT_PATH = TSV_DIR / "07_tcga_phenotype_backfill_qc.tsv"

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

MAP_HEADER = ["comparison_id", "sample_id", "group_label", "included_flag"]


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def write_tsv(path: Path, header: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in header})


def backup(path: Path, stamp: str) -> Path:
    backup_path = path.with_name(f"{path.name}.backup_before_tcga_phenotype_map_{stamp}")
    shutil.copy2(path, backup_path)
    return backup_path


def norm(value: object) -> str:
    text = str(value or "").strip()
    text = text.replace("_", " ")
    text = re.sub(r"[-]+", " ", text)
    text = re.sub(r"[\[\]\(\),/]+", " ", text)
    text = re.sub(r"\s+", " ", text)
    return text.strip().casefold()


def tcga_code_from_cohort(cohort_id: str) -> str:
    return cohort_id.removeprefix("COH_TCGA_")


def sample_id(code: str, sample_name: str) -> str:
    return f"SMP_TCGA_{code}_{sample_name}"


def patient_id(row: dict[str, str], sample_name: str) -> str:
    for key in ["_PATIENT", "bcr_patient_barcode", "patient_id"]:
        if row.get(key):
            return row[key]
    parts = sample_name.split("-")
    return "-".join(parts[:3]) if len(parts) >= 3 else ""


def sample_type(row: dict[str, str]) -> str:
    return row.get("sample_type", "").strip()


def is_normal(row: dict[str, str]) -> bool:
    st = norm(sample_type(row))
    return st == "solid tissue normal" or st == "normal"


def is_case_sample(row: dict[str, str]) -> bool:
    st = norm(sample_type(row))
    return st not in {"", "solid tissue normal", "normal"}


def survival_days(row: dict[str, str]) -> float | None:
    for key in ["days_to_death", "days_to_last_followup", "OS_Time_nature2012", "CDE_survival_time"]:
        value = str(row.get(key, "") or "").strip()
        if not value:
            continue
        try:
            return float(value)
        except ValueError:
            continue
    return None


def percentile(sorted_vals: list[float], p: float) -> float:
    if not sorted_vals:
        return 0.0
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    pos = (len(sorted_vals) - 1) * p
    lo = int(pos)
    hi = min(lo + 1, len(sorted_vals) - 1)
    frac = pos - lo
    return sorted_vals[lo] * (1 - frac) + sorted_vals[hi] * frac


def survival_group(row: dict[str, str], scheme: str, thresholds: dict[str, float]) -> str:
    days = survival_days(row)
    if days is None:
        return ""
    if scheme == "mean":
        return "Below_Mean_Survival" if days < thresholds["mean"] else "Above_Mean_Survival"
    if scheme == "median":
        return "Short_Survival" if days < thresholds["median"] else "Long_Survival"
    if scheme == "quartile":
        if days <= thresholds["q1"]:
            return "Q1"
        if days <= thresholds["q2"]:
            return "Q2"
        if days <= thresholds["q3"]:
            return "Q3"
        return "Q4"
    return ""


def phenotype_rows(path_text: str) -> list[dict[str, str]]:
    if not path_text:
        return []
    path = Path(path_text)
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8", errors="replace", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_definition(definition: str) -> tuple[str, str]:
    if "=" not in definition:
        return "", ""
    field, value = definition.split("=", 1)
    return field.strip(), value.strip()


def sample_row_from_pheno(code: str, cohort_id: str, row: dict[str, str]) -> dict[str, str]:
    sid = row.get("sampleID", "").strip()
    st = sample_type(row)
    return {
        "sample_id": sample_id(code, sid),
        "cohort_id": cohort_id,
        "sample_name_original": sid,
        "sample_type": st,
        "patient_id": patient_id(row, sid),
        "tissue_type": row.get("_primary_site", ""),
        "disease_status": "normal" if is_normal(row) else ("tumor" if st else ""),
        "sex": row.get("gender", "") or row.get("Gender_nature2012", ""),
        "age": row.get("age_at_initial_pathologic_diagnosis", "") or row.get("Age_at_Initial_Pathologic_Diagnosis_nature2012", ""),
        "clinical_stage": row.get("clinical_stage", "") or row.get("AJCC_Stage_nature2012", ""),
        "subtype": row.get("histological_type", "") or row.get("PAM50_mRNA_nature2012", "") or row.get("GeneExp_Subtype", "") or row.get("Expression_Subtype", ""),
        "treatment_status": row.get("history_of_neoadjuvant_treatment", ""),
        "survival_status": row.get("vital_status", "") or row.get("Vital_Status_nature2012", "") or row.get("CDE_vital_status", ""),
        "sample_note": "Imported from TCGA phenotype file for phenotype-derived comparison mapping",
    }


def main() -> None:
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backups = [backup(path, stamp) for path in [SAMPLE_PATH, COMPARISON_PATH, MAP_PATH]]

    cohort_header, cohorts = read_tsv(COHORT_PATH)
    sample_header, samples = read_tsv(SAMPLE_PATH)
    comp_header, comparisons = read_tsv(COMPARISON_PATH)
    map_header, maps = read_tsv(MAP_PATH)

    cohort_by_id = {row["cohort_id"]: row for row in cohorts}
    sample_ids = {row["sample_id"] for row in samples}
    sample_by_name = {(row["cohort_id"], row["sample_name_original"]): row["sample_id"] for row in samples}
    tcga_comparisons = [row for row in comparisons if row["comparison_id"].startswith("CMP_TCGA_")]
    target_comp_ids = {row["comparison_id"] for row in tcga_comparisons}
    kept_maps = [row for row in maps if row["comparison_id"] not in target_comp_ids]
    existing_map_keys = {(row["comparison_id"], row["sample_id"]) for row in kept_maps}

    phenotype_cache: dict[str, list[dict[str, str]]] = {}
    added_samples: list[dict[str, str]] = []
    added_maps: list[dict[str, str]] = []
    report: list[dict[str, str]] = []
    counts_by_comp: dict[str, Counter[str]] = defaultdict(Counter)

    for comp in tcga_comparisons:
        cid = comp["comparison_id"]
        if cid not in target_comp_ids:
            continue
        cohort_id = comp["cohort_id"]
        cohort = cohort_by_id.get(cohort_id)
        if not cohort:
            report.append({"comparison_id": cid, "issue": "missing_cohort", "detail": cohort_id})
            continue
        code = tcga_code_from_cohort(cohort_id)
        rows = phenotype_cache.setdefault(cohort_id, phenotype_rows(cohort.get("phenotype_file_path", "")))
        if not rows:
            report.append({"comparison_id": cid, "issue": "missing_phenotype_rows", "detail": cohort.get("phenotype_file_path", "")})
            continue

        if not any(row["cohort_id"] == cohort_id for row in samples + added_samples):
            for pheno in rows:
                sid_original = pheno.get("sampleID", "").strip()
                if not sid_original:
                    continue
                sid = sample_id(code, sid_original)
                if sid not in sample_ids:
                    new_sample = sample_row_from_pheno(code, cohort_id, pheno)
                    added_samples.append(new_sample)
                    sample_ids.add(sid)
                    sample_by_name[(cohort_id, sid_original)] = sid

        group_a = comp["group_a_label"]
        group_b = comp["group_b_label"]

        if comp["analysis_level"] == "survival":
            scheme = ""
            definition = comp.get("group_a_definition", "")
            if "survival_group_" in definition:
                scheme = definition.split("survival_group_", 1)[1].split("=", 1)[0].strip()
            valid_days = sorted(
                survival_days(row)
                for row in rows
                if is_case_sample(row) and survival_days(row) is not None
            )
            valid_days = [v for v in valid_days if v is not None]
            if not valid_days:
                report.append({"comparison_id": cid, "issue": "no_survival_days", "detail": cohort_id})
                continue
            thresholds = {
                "mean": sum(valid_days) / len(valid_days),
                "median": percentile(valid_days, 0.5),
                "q1": percentile(valid_days, 0.25),
                "q2": percentile(valid_days, 0.5),
                "q3": percentile(valid_days, 0.75),
            }
            for pheno in rows:
                sid_original = pheno.get("sampleID", "").strip()
                sid = sample_by_name.get((cohort_id, sid_original))
                if not sid:
                    continue
                label = ""
                if is_normal(pheno):
                    label = group_b
                elif is_case_sample(pheno) and survival_group(pheno, scheme, thresholds) == group_a:
                    label = group_a
                if label and (cid, sid) not in existing_map_keys:
                    added_maps.append({"comparison_id": cid, "sample_id": sid, "group_label": label, "included_flag": "TRUE"})
                    existing_map_keys.add((cid, sid))
                    counts_by_comp[cid][label] += 1
        else:
            field, value = parse_definition(comp.get("group_a_definition", ""))
            if not field:
                report.append({"comparison_id": cid, "issue": "cannot_parse_group_a_definition", "detail": comp.get("group_a_definition", "")})
                continue
            for pheno in rows:
                sid_original = pheno.get("sampleID", "").strip()
                sid = sample_by_name.get((cohort_id, sid_original))
                if not sid:
                    continue
                label = ""
                if is_normal(pheno):
                    label = group_b
                elif norm(pheno.get(field, "")) == norm(value):
                    label = group_a
                if label and (cid, sid) not in existing_map_keys:
                    added_maps.append({"comparison_id": cid, "sample_id": sid, "group_label": label, "included_flag": "TRUE"})
                    existing_map_keys.add((cid, sid))
                    counts_by_comp[cid][label] += 1

    all_maps = kept_maps + added_maps
    map_counts: dict[str, Counter[str]] = defaultdict(Counter)
    for row in all_maps:
        if str(row.get("included_flag", "")).upper() == "TRUE":
            map_counts[row["comparison_id"]][row["group_label"]] += 1

    updated_comparisons = []
    for comp in comparisons:
        if comp["comparison_id"] in target_comp_ids:
            c = map_counts.get(comp["comparison_id"], Counter())
            if c.get(comp["group_a_label"]):
                comp["n_group_a"] = str(c[comp["group_a_label"]])
            if c.get(comp["group_b_label"]):
                comp["n_group_b"] = str(c[comp["group_b_label"]])
            if not comp.get("n_group_a") or not comp.get("n_group_b"):
                report.append(
                    {
                        "comparison_id": comp["comparison_id"],
                        "issue": "missing_count_after_mapping",
                        "detail": ";".join(f"{k}:{v}" for k, v in sorted(c.items())),
                    }
                )
        updated_comparisons.append(comp)

    write_tsv(SAMPLE_PATH, sample_header or SAMPLE_HEADER, samples + added_samples)
    write_tsv(COMPARISON_PATH, comp_header, updated_comparisons)
    write_tsv(MAP_PATH, map_header or MAP_HEADER, all_maps)
    write_tsv(REPORT_PATH, ["comparison_id", "issue", "detail"], report)

    print("Backups:")
    for path in backups:
        print(f"  {path}")
    print(f"Regenerated TCGA comparisons: {len(target_comp_ids)}")
    print(f"Added samples: {len(added_samples)}")
    print(f"Added sample-map rows: {len(added_maps)}")
    print(f"QC report rows: {len(report)}")
    print(f"QC report: {REPORT_PATH}")


if __name__ == "__main__":
    main()
