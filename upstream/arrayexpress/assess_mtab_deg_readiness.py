from pathlib import Path
import csv
import os
import re
import zipfile
from collections import Counter, defaultdict


WORKSPACE = str((Path(__file__).resolve().parents[2] / 'work') / "arrayexpress")
MANIFEST_PATH = os.path.join(WORKSPACE, "deg_work", "p1_ready_download_manifest.tsv")
DOWNLOAD_ROOT = os.path.join(WORKSPACE, "deg_work", "downloads")
OUT_DIR = os.path.join(WORKSPACE, "deg_work", "readiness")


def read_tsv(path):
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, rows, fieldnames):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def normalize_url(url):
    url = (url or "").strip()
    if url.startswith("ftp://"):
        return "http://" + url[len("ftp://") :]
    return url


def inspect_zip_members(path):
    if not path.lower().endswith(".zip"):
        return []
    if not zipfile.is_zipfile(path):
        return []
    try:
        with zipfile.ZipFile(path, "r") as zf:
            return [name for name in zf.namelist() if not name.endswith("/")]
    except Exception:
        return []


def classify_members(member_names):
    text = " ".join(name.lower() for name in member_names)
    if any(re.search(r"(^|[/_])counts?(\.|_|$)", name.lower()) for name in member_names):
        return "count_like"
    if any(token in text for token in ["count matrix", "counts matrix", "readspergene"]):
        return "count_like"
    if any(token in text for token in ["normalized", "rlog", "fpkm", "tpm", "cpm", "rpkm", "expression", "expr", "signal", "intensity", "rma_values"]):
        return "expression_like"
    if any(token in text for token in ["deg", "differential", "logfc"]):
        return "deg_result_like"
    if any(token in text for token in ["bed", "bw", "bigwig", "bam", "peak", "chip", "atac", "faire"]):
        return "non_expression_signal"
    if member_names:
        return "other_zip_content"
    return "unknown"


def dataset_readiness(member_kinds):
    kinds = set(member_kinds)
    if "count_like" in kinds:
        return "ready_count_or_counts_merge"
    if "expression_like" in kinds:
        return "ready_expression_matrix_like"
    if kinds and kinds <= {"deg_result_like"}:
        return "deg_only_not_recomputable"
    if "other_zip_content" in kinds:
        return "needs_manual_parser"
    if "non_expression_signal" in kinds:
        return "not_expression"
    return "unknown"


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    manifest_rows = read_tsv(MANIFEST_PATH)

    unique_files = {}
    for row in manifest_rows:
        url = normalize_url(row["download_url"])
        file_name = os.path.basename(url) or row["derived_file_name"]
        file_path = os.path.join(row["download_subdir"], file_name)
        key = (row["dataset_id"], file_name)
        unique_files[key] = {
            "dataset_id": row["dataset_id"],
            "technology_category": row["technology_category"],
            "organisms": row["organisms"],
            "file_name": file_name,
            "download_url": url,
            "path": file_path,
        }

    file_rows = []
    dataset_map = defaultdict(list)
    for item in unique_files.values():
        exists = os.path.exists(item["path"]) and os.path.getsize(item["path"]) > 0
        member_names = inspect_zip_members(item["path"]) if exists else []
        member_kind = classify_members(member_names)
        row = {
            "dataset_id": item["dataset_id"],
            "technology_category": item["technology_category"],
            "organisms": item["organisms"],
            "file_name": item["file_name"],
            "download_url": item["download_url"],
            "path": item["path"],
            "exists_on_disk": "yes" if exists else "no",
            "zip_member_count": str(len(member_names)),
            "member_kind": member_kind,
            "member_preview": " | ".join(member_names[:10]),
        }
        file_rows.append(row)
        if exists:
            dataset_map[item["dataset_id"]].append(row)

    dataset_rows = []
    summary_counter = Counter()
    for dataset_id, rows in sorted(dataset_map.items()):
        readiness = dataset_readiness(row["member_kind"] for row in rows)
        summary_counter[(rows[0]["technology_category"], readiness)] += 1
        dataset_rows.append(
            {
                "dataset_id": dataset_id,
                "technology_category": rows[0]["technology_category"],
                "organisms": rows[0]["organisms"],
                "downloaded_unique_files": str(len(rows)),
                "member_kinds": "|".join(sorted({row["member_kind"] for row in rows})),
                "deg_readiness": readiness,
                "file_names": " | ".join(row["file_name"] for row in rows[:10]),
            }
        )

    summary_rows = [
        {
            "technology_category": tech,
            "deg_readiness": readiness,
            "dataset_count": str(count),
        }
        for (tech, readiness), count in sorted(summary_counter.items())
    ]

    write_tsv(
        os.path.join(OUT_DIR, "mtab_download_file_inventory.tsv"),
        sorted(file_rows, key=lambda r: (r["dataset_id"], r["file_name"])),
        [
            "dataset_id",
            "technology_category",
            "organisms",
            "file_name",
            "download_url",
            "path",
            "exists_on_disk",
            "zip_member_count",
            "member_kind",
            "member_preview",
        ],
    )
    write_tsv(
        os.path.join(OUT_DIR, "mtab_dataset_deg_readiness.tsv"),
        dataset_rows,
        [
            "dataset_id",
            "technology_category",
            "organisms",
            "downloaded_unique_files",
            "member_kinds",
            "deg_readiness",
            "file_names",
        ],
    )
    write_tsv(
        os.path.join(OUT_DIR, "mtab_dataset_deg_readiness_summary.tsv"),
        summary_rows,
        ["technology_category", "deg_readiness", "dataset_count"],
    )

    print("downloaded_unique_files", len([row for row in file_rows if row["exists_on_disk"] == "yes"]))
    print("downloaded_datasets", len(dataset_rows))
    print("ready_datasets", sum(1 for row in dataset_rows if row["deg_readiness"] in {"ready_count_or_counts_merge", "ready_expression_matrix_like"}))
    for row in summary_rows:
        print(row["technology_category"], row["deg_readiness"], row["dataset_count"])


if __name__ == "__main__":
    main()
