from __future__ import annotations

import csv
import math
import re
import shutil
from collections import Counter
from datetime import datetime
from pathlib import Path


ROOT = (Path(__file__).resolve().parents[2] / 'work')
TSV_DIR = ROOT / "schema" / "tsv_templates"
SUBTYPE_DIR = ROOT / "tcga_subtype"

COHORT_PATH = TSV_DIR / "03_cohort_meta.tsv"
COMPARISON_PATH = TSV_DIR / "06_comparison_meta.tsv"
DEG_PATH = TSV_DIR / "08_deg_result.tsv"
REGISTRY_PATH = TSV_DIR / "09_data_file_registry.tsv"
SUMMARY_PATH = TSV_DIR / "12_tcga_subtype_summary.tsv"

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
    backup_path = path.with_name(f"{path.name}.backup_before_tcga_subtype_sync_{stamp}")
    shutil.copy2(path, backup_path)
    return backup_path


def normalize_label(raw: str) -> str:
    return re.sub(r"\s+", " ", raw.replace("_", " ")).strip()


def slugify(raw: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9]+", "_", raw.strip())
    return cleaned.strip("_").upper() or "UNKNOWN"


def comparison_id(code: str, field: str, group: str) -> str:
    return f"CMP_TCGA_{code}_{slugify(field)}_{slugify(group)}_VS_NORMAL"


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
    return str(abs(logfc) * (-math.log10(max(fdr, 1e-300))))


def deg_row(cid: str, gene: str, logfc_text: str, p_text: str, fdr_text: str) -> dict[str, str]:
    logfc = as_float(logfc_text)
    fdr = as_float(fdr_text)
    direction = "flat"
    if logfc is not None and logfc > 0:
        direction = "up"
    elif logfc is not None and logfc < 0:
        direction = "down"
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
        "significant_flag": "TRUE" if fdr is not None and fdr < 0.05 and logfc is not None else "FALSE",
        "rank_score": rank_score(logfc, fdr),
    }


def parse_sample_stats(path: Path) -> dict[str, dict[str, int]]:
    stats: dict[str, dict[str, int]] = {}
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            field = (row.get("Field") or "").strip()
            counts: dict[str, int] = {}
            for item in (row.get("Counts") or "").split(";"):
                if ":" not in item:
                    continue
                label, value = item.split(":", 1)
                try:
                    counts[label.strip() or "Unknown"] = int(value.strip())
                except ValueError:
                    continue
            stats[field] = counts
    return stats


def parse_fc_columns(path: Path, code: str) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        header = next(csv.reader(handle))
    columns: list[dict[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for column in header[1:]:
        match = re.match(rf"^{re.escape(code)}_FC_(.+)_vs_Normal_(.+)$", column)
        if not match:
            continue
        field = match.group(1)
        raw_group = match.group(2)
        if (field, raw_group) in seen:
            continue
        seen.add((field, raw_group))
        columns.append(
            {
                "field": field,
                "raw_group": raw_group,
                "group": normalize_label(raw_group),
                "fc_col": column,
                "p_col": f"{code}_Pvalue_{field}_vs_Normal_{raw_group}",
                "fdr_col": f"{code}_FDR_{field}_vs_Normal_{raw_group}",
            }
        )
    return columns


def build_comparison_rows(
    summary_rows: list[dict[str, str]],
    cohort_by_id: dict[str, dict[str, str]],
    existing_by_id: dict[str, dict[str, str]],
) -> tuple[list[dict[str, str]], set[str], Counter]:
    rows: list[dict[str, str]] = []
    ids: set[str] = set()
    stats_counter: Counter = Counter()

    for summary in summary_rows:
        code = summary["project_code"]
        cohort_id = f"COH_TCGA_{code}"
        if cohort_id not in cohort_by_id:
            stats_counter["missing_cohort"] += 1
            continue
        fc_path = Path(summary["fc_file_path"])
        stats_path = Path(summary["sample_stats_path"])
        if not fc_path.exists() or not stats_path.exists():
            stats_counter["missing_input_file"] += 1
            continue
        sample_stats = parse_sample_stats(stats_path)
        normal_count = str(sample_stats.get("sample_type", {}).get("Solid Tissue Normal", ""))
        for comp in parse_fc_columns(fc_path, code):
            cid = comparison_id(code, comp["field"], comp["group"])
            ids.add(cid)
            existing = existing_by_id.get(cid, {})
            n_group_a = existing.get("n_group_a") or str(sample_stats.get(comp["field"], {}).get(comp["group"], ""))
            n_group_b = existing.get("n_group_b") or normal_count
            rows.append(
                {
                    "comparison_id": cid,
                    "cohort_id": cohort_id,
                    "comparison_name": f"{code} {comp['field'].replace('_', ' ')} {comp['group']} vs normal",
                    "comparison_type": "differential_expression",
                    "analysis_level": comp["field"],
                    "group_a_label": comp["group"],
                    "group_b_label": "normal",
                    "group_a_definition": f"{comp['field']} = {comp['group']}",
                    "group_b_definition": "sample_type = Solid Tissue Normal",
                    "n_group_a": n_group_a,
                    "n_group_b": n_group_b,
                    "analysis_method": "Welch t-test + Benjamini-Hochberg FDR",
                    "normalization_method": "log2(case_mean/control_mean)",
                    "logfc_cutoff": "",
                    "fdr_cutoff": "",
                    "paired_design": "FALSE",
                    "batch_adjusted": "FALSE",
                    "comparison_status": "completed",
                    "comparison_note": f"Imported from subtype-aware TCGA result column: {comp['fc_col']}",
                }
            )
    return rows, ids, stats_counter


def build_registry_rows(summary_rows: list[dict[str, str]]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for summary in summary_rows:
        code = summary["project_code"]
        cohort_id = f"COH_TCGA_{code}"
        rows.extend(
            [
                {
                    "file_id": f"FIL_TCGA_{code}_SUBTYPE_FC",
                    "cohort_id": cohort_id,
                    "comparison_id": "",
                    "file_type": "deg_fc_wide_subtype",
                    "file_path": summary["fc_file_path"],
                    "file_format": "csv",
                    "file_version": "v1",
                    "source_note": f"Subtype-aware log2FC wide result file for {code}",
                    "generated_by": "tcga_subtype_pipeline",
                    "created_at": "2026-04-15",
                },
                {
                    "file_id": f"FIL_TCGA_{code}_SUBTYPE_PFDR",
                    "cohort_id": cohort_id,
                    "comparison_id": "",
                    "file_type": "deg_pvalue_fdr_wide_subtype",
                    "file_path": summary["pfdr_file_path"],
                    "file_format": "csv",
                    "file_version": "v1",
                    "source_note": f"Subtype-aware Pvalue/FDR wide result file for {code}",
                    "generated_by": "tcga_subtype_pipeline",
                    "created_at": "2026-04-15",
                },
                {
                    "file_id": f"FIL_TCGA_{code}_SUBTYPE_STATS",
                    "cohort_id": cohort_id,
                    "comparison_id": "",
                    "file_type": "sample_stats_summary_subtype",
                    "file_path": summary["sample_stats_path"],
                    "file_format": "csv",
                    "file_version": "v1",
                    "source_note": f"Subtype-aware sample summary counts for {code}",
                    "generated_by": "tcga_subtype_pipeline",
                    "created_at": "2026-04-15",
                },
            ]
        )
    excluded = SUBTYPE_DIR / "Excluded_Categories_Summary.csv"
    if excluded.exists():
        rows.append(
            {
                "file_id": "FIL_TCGA_SUBTYPE_EXCLUDED_SUMMARY",
                "cohort_id": "",
                "comparison_id": "",
                "file_type": "qc_excluded_category_summary",
                "file_path": str(excluded),
                "file_format": "csv",
                "file_version": "v1",
                "source_note": "Global subtype pipeline QC summary for excluded categories",
                "generated_by": "tcga_subtype_pipeline",
                "created_at": "2026-04-15",
            }
        )
    return rows


def append_subtype_deg(writer: csv.DictWriter, header: list[str], summary_rows: list[dict[str, str]]) -> tuple[int, Counter]:
    written = 0
    stats_counter: Counter = Counter()
    for summary in summary_rows:
        code = summary["project_code"]
        fc_path = Path(summary["fc_file_path"])
        pfdr_path = Path(summary["pfdr_file_path"])
        if not fc_path.exists() or not pfdr_path.exists():
            stats_counter["missing_deg_input_file"] += 1
            continue
        comps = parse_fc_columns(fc_path, code)
        with fc_path.open("r", encoding="utf-8-sig", errors="replace", newline="") as fc_handle, pfdr_path.open(
            "r", encoding="utf-8-sig", errors="replace", newline=""
        ) as pfdr_handle:
            fc_reader = csv.DictReader(fc_handle)
            pfdr_reader = csv.DictReader(pfdr_handle)
            pfdr_fields = set(pfdr_reader.fieldnames or [])
            usable = [comp for comp in comps if comp["p_col"] in pfdr_fields and comp["fdr_col"] in pfdr_fields]
            stats_counter["missing_pfdr_columns"] += len(comps) - len(usable)
            for fc_row, pfdr_row in zip(fc_reader, pfdr_reader):
                gene = fc_row.get("Gene", "")
                if gene != pfdr_row.get("Gene", gene):
                    stats_counter["gene_order_mismatch"] += 1
                for comp in usable:
                    cid = comparison_id(code, comp["field"], comp["group"])
                    writer.writerow(
                        {key: deg_row(cid, gene, fc_row.get(comp["fc_col"], ""), pfdr_row.get(comp["p_col"], ""), pfdr_row.get(comp["fdr_col"], "")).get(key, "") for key in header}
                    )
                    written += 1
    return written, stats_counter


def rewrite_deg_stream(subtype_ids: set[str], summary_rows: list[dict[str, str]]) -> tuple[int, int, int, Counter]:
    tmp_path = DEG_PATH.with_suffix(".tmp_tcga_subtype_sync.tsv")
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
            if row.get("comparison_id", "") in subtype_ids:
                removed += 1
                continue
            writer.writerow({key: row.get(key, "") for key in header})
            kept += 1
        written, stats_counter = append_subtype_deg(writer, header, summary_rows)
    tmp_path.replace(DEG_PATH)
    return kept, removed, written, stats_counter


def main() -> None:
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backups = [backup(path, stamp) for path in [COMPARISON_PATH, DEG_PATH, REGISTRY_PATH, SUMMARY_PATH]]

    cohort_header, cohorts = read_tsv(COHORT_PATH)
    comp_header, comparisons = read_tsv(COMPARISON_PATH)
    registry_header, registry = read_tsv(REGISTRY_PATH)
    summary_header, summary_rows = read_tsv(SUMMARY_PATH)

    cohort_by_id = {row["cohort_id"]: row for row in cohorts}
    existing_by_id = {row["comparison_id"]: row for row in comparisons}
    subtype_rows, subtype_ids, comparison_stats = build_comparison_rows(summary_rows, cohort_by_id, existing_by_id)

    kept_comparisons = [
        row
        for row in comparisons
        if not (row["comparison_id"].startswith("CMP_TCGA_") and "_SURVIVAL_" not in row["comparison_id"])
    ]
    write_tsv(COMPARISON_PATH, comp_header or COMPARISON_HEADER, kept_comparisons + subtype_rows)

    kept_registry = [
        row
        for row in registry
        if row.get("generated_by") != "tcga_subtype_pipeline"
        and "_SUBTYPE_" not in row.get("file_id", "")
        and row.get("file_id") != "FIL_TCGA_SUBTYPE_EXCLUDED_SUMMARY"
    ]
    subtype_registry = build_registry_rows(summary_rows)
    write_tsv(REGISTRY_PATH, registry_header or REGISTRY_HEADER, kept_registry + subtype_registry)

    kept_deg, removed_deg, written_deg, deg_stats = rewrite_deg_stream(subtype_ids, summary_rows)

    print("Backups:")
    for path in backups:
        print(f"  {path}")
    print(f"Subtype summary projects: {len(summary_rows)}")
    print(f"Subtype comparisons synced: {len(subtype_rows)}")
    print(f"DEG rows kept: {kept_deg}")
    print(f"Existing subtype DEG rows removed: {removed_deg}")
    print(f"Subtype DEG rows written: {written_deg}")
    print(f"Subtype registry rows written: {len(subtype_registry)}")
    print(f"Comparison build stats: {dict(comparison_stats)}")
    print(f"DEG build stats: {dict(deg_stats)}")


if __name__ == "__main__":
    main()
