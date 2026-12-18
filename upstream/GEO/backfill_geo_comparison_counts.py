from __future__ import annotations

import csv
import shutil
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path


ROOT = (Path(__file__).resolve().parents[2] / 'work')
TSV_DIR = ROOT / "schema" / "tsv_templates"
COMPARISON_PATH = TSV_DIR / "06_comparison_meta.tsv"
MAP_PATH = TSV_DIR / "07_comparison_sample_map.tsv"
REPORT_PATH = TSV_DIR / "06_geo_count_backfill_qc.tsv"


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


def main() -> None:
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backup_path = COMPARISON_PATH.with_name(f"{COMPARISON_PATH.name}.backup_before_geo_count_backfill_{stamp}")
    shutil.copy2(COMPARISON_PATH, backup_path)

    comp_header, comparisons = read_tsv(COMPARISON_PATH)
    _, maps = read_tsv(MAP_PATH)

    counts: dict[str, Counter[str]] = defaultdict(Counter)
    for row in maps:
        if row.get("included_flag", "").strip().upper() not in {"TRUE", "T", "YES", "Y", "1"}:
            continue
        cid = row.get("comparison_id", "")
        if cid.startswith("CMP_GEO_"):
            counts[cid][row.get("group_label", "")] += 1

    updated = 0
    already_filled = 0
    problems: list[dict[str, object]] = []

    for row in comparisons:
        cid = row.get("comparison_id", "")
        if not cid.startswith("CMP_GEO_"):
            continue

        group_a = row.get("group_a_label", "")
        group_b = row.get("group_b_label", "")
        group_counts = counts.get(cid, Counter())
        n_a = group_counts.get(group_a, 0)
        n_b = group_counts.get(group_b, 0)

        issue_parts = []
        if not group_counts:
            issue_parts.append("no_sample_map")
        if not group_a:
            issue_parts.append("missing_group_a_label")
        if not group_b:
            issue_parts.append("missing_group_b_label")
        if group_a and n_a == 0:
            issue_parts.append("group_a_count_zero")
        if group_b and n_b == 0:
            issue_parts.append("group_b_count_zero")
        if len(group_counts) > 2:
            issue_parts.append("extra_group_labels_in_map")

        old_a = row.get("n_group_a", "")
        old_b = row.get("n_group_b", "")
        if old_a or old_b:
            already_filled += 1

        if n_a:
            row["n_group_a"] = str(n_a)
        if n_b:
            row["n_group_b"] = str(n_b)
        if (not old_a and n_a) or (not old_b and n_b):
            updated += 1

        if issue_parts:
            problems.append(
                {
                    "comparison_id": cid,
                    "group_a_label": group_a,
                    "group_b_label": group_b,
                    "n_group_a_from_map": n_a,
                    "n_group_b_from_map": n_b,
                    "map_group_counts": ";".join(f"{k}:{v}" for k, v in sorted(group_counts.items())),
                    "issue": ";".join(issue_parts),
                }
            )

    write_tsv(COMPARISON_PATH, comp_header, comparisons)
    write_tsv(
        REPORT_PATH,
        [
            "comparison_id",
            "group_a_label",
            "group_b_label",
            "n_group_a_from_map",
            "n_group_b_from_map",
            "map_group_counts",
            "issue",
        ],
        problems,
    )

    print(f"Backup: {backup_path}")
    print(f"Updated GEO comparison rows: {updated}")
    print(f"Previously filled GEO rows: {already_filled}")
    print(f"QC problem rows: {len(problems)}")
    print(f"QC report: {REPORT_PATH}")


if __name__ == "__main__":
    main()
