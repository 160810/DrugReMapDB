from __future__ import annotations

import csv
import math
import shutil
from collections import Counter
from datetime import datetime
from pathlib import Path


ROOT = (Path(__file__).resolve().parents[2] / 'work')
TSV_DIR = ROOT / "schema" / "tsv_templates"
LIFE_DIR = ROOT / "tcga_life"

COHORT_PATH = TSV_DIR / "03_cohort_meta.tsv"
COMPARISON_PATH = TSV_DIR / "06_comparison_meta.tsv"
DEG_PATH = TSV_DIR / "08_deg_result.tsv"
REGISTRY_PATH = TSV_DIR / "09_data_file_registry.tsv"
SUMMARY_PATH = TSV_DIR / "11_tcga_life_summary.tsv"

COMPARISON_HEADER = [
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
]

DEG_HEADER = [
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

REGISTRY_HEADER = [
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
]

SCHEMES = [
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


def rewrite_deg_stream(life_ids: set[str], life_deg: list[dict[str, str]]) -> tuple[int, int]:
    tmp_path = DEG_PATH.with_suffix(".tmp_tcga_life_sync.tsv")
    kept = 0
    removed = 0
    with DEG_PATH.open("r", encoding="utf-8-sig", errors="replace", newline="") as src, tmp_path.open(
        "w", encoding="utf-8", newline=""
    ) as dst:
        reader = csv.DictReader(src, delimiter="\t")
        header = list(reader.fieldnames or DEG_HEADER)
        writer = csv.DictWriter(dst, fieldnames=header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in reader:
            if row.get("comparison_id", "") in life_ids:
                removed += 1
                continue
            writer.writerow({key: row.get(key, "") for key in header})
            kept += 1
        for row in life_deg:
            writer.writerow({key: row.get(key, "") for key in header})
    tmp_path.replace(DEG_PATH)
    return kept, removed


def backup(path: Path, stamp: str) -> Path:
    backup_path = path.with_name(f"{path.name}.backup_before_tcga_life_sync_{stamp}")
    shutil.copy2(path, backup_path)
    return backup_path


def comparison_id(code: str, scheme: str, group: str) -> str:
    return f"CMP_TCGA_{code}_SURVIVAL_{scheme.upper()}_{group.upper()}_VS_NORMAL"


def file_id(code: str, scheme: str) -> str:
    return f"FIL_TCGA_{code}_LIFE_{scheme.upper()}"


def as_float(value: str) -> float | None:
    try:
        val = float(value)
    except Exception:
        return None
    if not math.isfinite(val):
        return None
    return val


def rank_score(logfc: float | None, fdr: float | None) -> str:
    if logfc is None or fdr is None:
        return ""
    clipped = max(fdr, 1e-300)
    return str(abs(logfc) * (-math.log10(clipped)))


def deg_row(cid: str, gene: str, logfc_text: str, p_text: str, fdr_text: str) -> dict[str, str]:
    logfc = as_float(logfc_text)
    fdr = as_float(fdr_text)
    direction = "flat"
    if logfc is not None and logfc > 0:
        direction = "up"
    elif logfc is not None and logfc < 0:
        direction = "down"
    significant = "TRUE" if fdr is not None and fdr < 0.05 and logfc is not None else "FALSE"
    return {
        "comparison_id": cid,
        "gene_symbol": gene,
        "gene_id": "",
        "logfc": logfc_text,
        "p_value": p_text,
        "fdr": fdr_text,
        "statistic": "",
        "avg_expression": "",
        "direction": direction,
        "significant_flag": significant,
        "rank_score": rank_score(logfc, fdr),
    }


def build_life_payload() -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], Counter]:
    _, cohorts = read_tsv(COHORT_PATH)
    cohort_by_id = {row["cohort_id"]: row for row in cohorts}
    stats: Counter = Counter()

    comparison_rows: list[dict[str, str]] = []
    deg_rows: list[dict[str, str]] = []
    registry_rows: dict[str, dict[str, str]] = {}
    summary_rows: list[dict[str, str]] = []

    for scheme in SCHEMES:
        _, run_rows = read_tsv(scheme["summary"])
        success_by_code: dict[str, list[str]] = {}
        for row in run_rows:
            if row.get("status") == "success":
                success_by_code.setdefault(row["cancer"], []).append(row[scheme["group_col"]])

        for code in sorted(success_by_code):
            data_file = scheme["dir"] / f"{code}_{scheme['file_suffix']}"
            cohort_id = f"COH_TCGA_{code}"
            if cohort_id not in cohort_by_id:
                stats["missing_cohort"] += 1
                continue
            if not data_file.exists():
                stats["missing_data_file"] += 1
                continue

            registry_rows[file_id(code, scheme["name"])] = {
                "file_id": file_id(code, scheme["name"]),
                "cohort_id": cohort_id,
                "comparison_id": "",
                "file_type": f"deg_fc_p_fdr_wide_survival_{scheme['name']}",
                "file_path": str(data_file),
                "file_format": "txt",
                "file_version": "v1",
                "source_note": f"TCGA life-stratified DEG result file using {scheme['name']} survival grouping",
                "generated_by": "tcga_life_pipeline",
                "created_at": "2025-12-24",
            }

            groups = [group for group in scheme["groups"] if group in success_by_code[code]]
            summary_rows.append(
                {
                    "scheme": scheme["name"],
                    "cancer": code,
                    "successful_groups": ",".join(groups),
                    "file_path": str(data_file),
                }
            )

            with data_file.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                fieldnames = reader.fieldnames or []
                for group in groups:
                    logfc_col = f"log2FC_{group}"
                    p_col = f"P.Value_{group}"
                    fdr_col = f"FDR_{group}"
                    if logfc_col not in fieldnames or p_col not in fieldnames or fdr_col not in fieldnames:
                        stats["missing_group_columns"] += 1
                        continue
                    cid = comparison_id(code, scheme["name"], group)
                    comparison_rows.append(
                        {
                            "comparison_id": cid,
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
                            "analysis_method": "tcga_life_pipeline",
                            "normalization_method": "TCGA_Xena_HiSeqV2_processed",
                            "logfc_cutoff": "",
                            "fdr_cutoff": "0.05",
                            "paired_design": "FALSE",
                            "batch_adjusted": "FALSE",
                            "comparison_status": "completed",
                            "comparison_note": f"Imported from tcga_life {scheme['name']} survival analysis file: {data_file.name}",
                        }
                    )

            with data_file.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                for row in reader:
                    gene = (row.get("gene") or "").strip()
                    if not gene:
                        continue
                    for group in groups:
                        cid = comparison_id(code, scheme["name"], group)
                        logfc_col = f"log2FC_{group}"
                        p_col = f"P.Value_{group}"
                        fdr_col = f"FDR_{group}"
                        if logfc_col in row and p_col in row and fdr_col in row:
                            deg_rows.append(deg_row(cid, gene, row[logfc_col], row[p_col], row[fdr_col]))

    stats["comparison_rows"] = len(comparison_rows)
    stats["deg_rows"] = len(deg_rows)
    stats["registry_rows"] = len(registry_rows)
    stats["summary_rows"] = len(summary_rows)
    return comparison_rows, deg_rows, list(registry_rows.values()), summary_rows, stats


def main() -> None:
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backups = [backup(path, stamp) for path in [COMPARISON_PATH, DEG_PATH, REGISTRY_PATH, SUMMARY_PATH]]

    comp_header, comparisons = read_tsv(COMPARISON_PATH)
    registry_header, registry = read_tsv(REGISTRY_PATH)

    life_comparisons, life_deg, life_registry, life_summary, stats = build_life_payload()
    life_ids = {row["comparison_id"] for row in life_comparisons}
    life_file_ids = {row["file_id"] for row in life_registry}

    comparisons = [
        row
        for row in comparisons
        if not (row.get("comparison_id", "").startswith("CMP_TCGA_") and "_SURVIVAL_" in row.get("comparison_id", ""))
    ]
    registry = [row for row in registry if row.get("file_id", "") not in life_file_ids]

    write_tsv(COMPARISON_PATH, comp_header or COMPARISON_HEADER, comparisons + life_comparisons)
    kept_deg, removed_deg = rewrite_deg_stream(life_ids, life_deg)
    write_tsv(REGISTRY_PATH, registry_header or REGISTRY_HEADER, registry + life_registry)
    write_tsv(SUMMARY_PATH, ["scheme", "cancer", "successful_groups", "file_path"], life_summary)

    print("Backups:")
    for path in backups:
        print(f"  {path}")
    print("TCGA life sync stats:")
    for key in sorted(stats):
        print(f"  {key}: {stats[key]}")
    print(f"  deg_rows_kept_existing: {kept_deg}")
    print(f"  deg_rows_removed_old_life: {removed_deg}")


if __name__ == "__main__":
    main()
