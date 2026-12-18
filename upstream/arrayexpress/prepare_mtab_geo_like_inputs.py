from pathlib import Path
import csv
import gzip
import io
import os
import re
import zipfile
from collections import Counter, defaultdict

import pandas as pd


WORKSPACE = str((Path(__file__).resolve().parents[2] / 'work') / "arrayexpress")
STRICT_PATH = os.path.join(WORKSPACE, "mtab_filter_results_strict", "comparisons_passed_strict.tsv")
READINESS_PATH = os.path.join(WORKSPACE, "deg_work", "readiness", "mtab_dataset_deg_readiness.tsv")
DOWNLOAD_ROOT = os.path.join(WORKSPACE, "deg_work", "downloads")
SDRF_ROOT = os.path.join(WORKSPACE, "sdrf", "sdrf_mtab")
OUT_ROOT = os.path.join(WORKSPACE, "deg_work", "geo_like_inputs")
EXPR_DIR = os.path.join(OUT_ROOT, "expression")
CLASS_DIR = os.path.join(OUT_ROOT, "class")
MANIFEST_PATH = os.path.join(OUT_ROOT, "mtab_geo_like_input_manifest.tsv")
SUMMARY_PATH = os.path.join(OUT_ROOT, "mtab_geo_like_input_summary.tsv")
COMPARISON_MANIFEST_PATH = os.path.join(OUT_ROOT, "mtab_geo_like_comparison_manifest.tsv")


def normalize(text):
    return " ".join(str(text or "").strip().split())


def keyify(text):
    text = normalize(text).lower()
    return re.sub(r"[^a-z0-9]+", "", text)


def generic_sample_name(text):
    return bool(re.fullmatch(r"sample[_ ]?0*\d+", normalize(text).lower()))


def split_sample_ids(text):
    return [item.replace("Source Name:", "", 1).strip() for item in normalize(text).split(";") if item.strip()]


def read_tsv(path):
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, rows, fieldnames):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def read_existing_tsv(path):
    return read_tsv(path) if os.path.exists(path) else []


def load_sdrf_rows(dataset_id):
    path = os.path.join(SDRF_ROOT, f"{dataset_id}.sdrf.txt")
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        return [{k: normalize(v) for k, v in row.items()} for row in csv.DictReader(fh, delimiter="\t")]


def unique_source_names(rows):
    seen = set()
    ordered = []
    for row in rows:
        source = normalize(row.get("Source Name", ""))
        if source and source not in seen:
            ordered.append(source)
            seen.add(source)
    return ordered


def build_alias_map(rows):
    alias_map = {}
    ambiguous = set()
    for row in rows:
        source = normalize(row.get("Source Name", ""))
        if not source:
            continue
        aliases = {
            source,
            normalize(row.get("Sample Name", "")),
            normalize(row.get("Extract Name", "")),
            normalize(row.get("Assay Name", "")),
            normalize(row.get("Labeled Extract Name", "")),
            normalize(row.get("Scan Name", "")),
            normalize(row.get("Array Data File", "")),
            os.path.splitext(os.path.basename(normalize(row.get("Array Data File", ""))))[0],
            os.path.basename(normalize(row.get("Array Data File", ""))),
            normalize(row.get("Derived Array Data File", "")),
            os.path.splitext(os.path.basename(normalize(row.get("Derived Array Data File", ""))))[0],
            os.path.basename(normalize(row.get("Derived Array Data File", ""))),
        }
        for alias in aliases:
            if not alias:
                continue
            alias_key = keyify(alias)
            if alias_key in alias_map and alias_map[alias_key] != source:
                ambiguous.add(alias_key)
            else:
                alias_map[alias_key] = source
    for alias_key in ambiguous:
        alias_map.pop(alias_key, None)
    return alias_map


def normalize_url(url):
    url = normalize(url)
    if url.startswith("ftp://"):
        return "http://" + url[len("ftp://") :]
    return url


def candidate_zip_files(dataset_id):
    dataset_dir = os.path.join(DOWNLOAD_ROOT, dataset_id)
    if not os.path.isdir(dataset_dir):
        return []
    return sorted(
        os.path.join(dataset_dir, name)
        for name in os.listdir(dataset_dir)
        if os.path.isfile(os.path.join(dataset_dir, name)) and name.lower().endswith(".zip")
    )


def read_table_from_bytes(data):
    text_preview = data.decode("utf-8", "replace").splitlines()
    skiprows_candidates = [0]
    header_markers = ("probe_id", "reporter identifier", "illumina_probe_id", "gene", "geneid", "genesymbol", "mirbaseid")
    for idx, line in enumerate(text_preview[:40]):
        stripped = line.strip().strip('"').lower()
        if stripped.startswith(header_markers) or "\tprobe_id" in stripped:
            if idx not in skiprows_candidates:
                skiprows_candidates.append(idx)
            break
    candidates = [("\t", "utf-8"), ("\t", "utf-8-sig"), (",", "utf-8"), (",", "utf-8-sig"), ("\t", "latin1"), (",", "latin1")]
    last_error = None
    for skiprows in skiprows_candidates:
        for sep, encoding in candidates:
            try:
                df = pd.read_csv(io.BytesIO(data), sep=sep, encoding=encoding, low_memory=False, skiprows=skiprows)
                if df.shape[1] >= 2:
                    return df
            except Exception as exc:
                last_error = exc
    if last_error is not None:
        raise last_error
    raise ValueError("Unable to parse table from bytes")


def parse_count_member(zf, member_name):
    data = zf.read(member_name)
    df = read_table_from_bytes(data)
    if df.shape[1] < 2:
        raise ValueError("Count member has fewer than 2 columns")

    first_col_name = str(df.columns[0]).strip().lower()
    member_base = os.path.splitext(os.path.basename(member_name))[0]

    # STAR ReadsPerGene files carry 4 count columns and summary rows first.
    if first_col_name in {"n_unmapped", "n_multimapping", "n_nomapping", "n_nofeature", "n_ambiguous"}:
        df = pd.read_csv(io.BytesIO(data), sep="\t", header=None, skiprows=4, low_memory=False)
        if df.shape[1] < 2:
            raise ValueError("ReadsPerGene member has fewer than 2 columns")
        df = df.iloc[:, :2].copy()
        df.columns = ["feature_id", member_base]
        df["feature_id"] = df["feature_id"].astype(str).str.strip()
        df = df[df["feature_id"] != ""]
        return df

    # Cufflinks-style per-sample tables often store the quantitative value in the last column.
    if df.shape[1] >= 4 and any(str(col).strip().lower() in {"fpkm", "tpm", "cpm"} for col in df.columns):
        value_col = next(col for col in df.columns if str(col).strip().lower() in {"fpkm", "tpm", "cpm"})
        feature_col = df.columns[1] if str(df.columns[1]).strip().lower() in {"gene_short_name", "gene_name"} else df.columns[0]
        df = df[[feature_col, value_col]].copy()
        df.columns = ["feature_id", member_base]
        df["feature_id"] = df["feature_id"].astype(str).str.strip()
        df = df[df["feature_id"] != ""]
        return df

    df = df.iloc[:, :2].copy()
    df.columns = ["feature_id", member_base]
    df["feature_id"] = df["feature_id"].astype(str).str.strip()
    df = df[df["feature_id"] != ""]
    return df


def parse_matrix_member(zf, member_name):
    data = zf.read(member_name)
    df = read_table_from_bytes(data)
    if df.shape[1] < 2:
        raise ValueError("Matrix member has fewer than 2 columns")
    featurecount_like = {"geneid"}
    if str(df.columns[0]).strip().lower() in featurecount_like or str(df.columns[0]).strip().lower().startswith("# program:featurecounts"):
        raw = pd.read_csv(io.BytesIO(data), sep="\t", comment="#", low_memory=False)
        if raw.shape[1] >= 7:
            value_cols = [raw.columns[0]] + list(raw.columns[6:])
            df = raw[value_cols].copy()
    signal_cols = [col for col in df.columns if str(col).endswith(".AVG_Signal")]
    if signal_cols:
        df = df[[df.columns[0]] + signal_cols].copy()
        rename_map = {col: str(col).rsplit(".", 1)[0] for col in signal_cols}
        df = df.rename(columns=rename_map)
    first_col = str(df.columns[0]).strip() or "feature_id"
    df = df.rename(columns={df.columns[0]: "feature_id"}).copy()
    df["feature_id"] = df["feature_id"].astype(str).str.strip()
    df = df[df["feature_id"] != ""]
    drop_columns = [col for col in df.columns if str(col).startswith("Unnamed")]
    if drop_columns:
        df = df.drop(columns=drop_columns)
    return df


def choose_best_member(member_names):
    ranked = []
    for name in member_names:
        lower = name.lower()
        score = 0
        if any(token in lower for token in ["count", "counts", "readspergene"]):
            score += 5
        if any(token in lower for token in ["normalized", "expression", "fpkm", "tpm", "cpm", "rpkm", "intensity", "signal", "rma"]):
            score += 4
        if any(token in lower for token in ["deg", "differential", "logfc", "fold"]):
            score -= 10
        if lower.endswith((".txt", ".tsv", ".csv")):
            score += 2
        ranked.append((score, name))
    ranked.sort(reverse=True)
    return ranked[0][1] if ranked else None


def load_expression_matrix(dataset_id):
    zip_paths = candidate_zip_files(dataset_id)
    errors = []
    for zip_path in zip_paths:
        if not zipfile.is_zipfile(zip_path):
            errors.append(f"not_zip:{os.path.basename(zip_path)}")
            continue
        try:
            with zipfile.ZipFile(zip_path, "r") as zf:
                member_names = [name for name in zf.namelist() if not name.endswith("/")]
                count_members = [name for name in member_names if re.search(r"(^|[/_])counts?(\.|_|$)", name.lower())]
                if len(count_members) >= 2:
                    merged = None
                    for member_name in count_members:
                        part = parse_count_member(zf, member_name)
                        merged = part if merged is None else merged.merge(part, on="feature_id", how="outer")
                    if merged is not None and merged.shape[1] >= 2:
                        return merged, os.path.basename(zip_path), "count_members_merged"

                best_member = choose_best_member(member_names)
                if best_member:
                    if best_member.lower().endswith(".zip"):
                        inner_data = zf.read(best_member)
                        with zipfile.ZipFile(io.BytesIO(inner_data), "r") as inner_zf:
                            inner_names = [name for name in inner_zf.namelist() if not name.endswith("/")]
                            inner_best = choose_best_member(inner_names)
                            if inner_best:
                                matrix = parse_matrix_member(inner_zf, inner_best)
                                if matrix.shape[1] >= 2:
                                    return matrix, os.path.basename(zip_path), f"nested_zip_member:{best_member}->{inner_best}"
                    matrix = parse_matrix_member(zf, best_member)
                    if matrix.shape[1] >= 2:
                        return matrix, os.path.basename(zip_path), f"matrix_member:{best_member}"
        except Exception as exc:
            errors.append(f"{os.path.basename(zip_path)}:{exc}")
    raise ValueError("; ".join(errors) if errors else "No usable zip file found")


def map_matrix_columns(matrix_columns, sdrf_rows):
    source_names = unique_source_names(sdrf_rows)
    alias_map = build_alias_map(sdrf_rows)
    mapped = {}
    unresolved = []
    for column in matrix_columns:
        alias_key = keyify(column)
        if alias_key in alias_map:
            mapped[column] = alias_map[alias_key]
        else:
            unresolved.append(column)

    if not unresolved:
        return mapped, "direct"

    candidate_columns = [column for column in matrix_columns if normalize(column)]
    if (
        len(candidate_columns) == len(source_names)
        and all(generic_sample_name(column) for column in candidate_columns)
        and not mapped
    ):
        for column, source_name in zip(candidate_columns, source_names):
            mapped[column] = source_name
        return mapped, "sequential_generic"

    return mapped, "partial_or_unresolved"


def coerce_numeric_matrix(df):
    value_columns = [col for col in df.columns if col != "feature_id"]
    for col in value_columns:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(axis=0, how="all", subset=value_columns)
    return df


def prepare_dataset_inputs(dataset_id, comparisons):
    sdrf_rows = load_sdrf_rows(dataset_id)
    matrix, source_zip, parser_mode = load_expression_matrix(dataset_id)
    matrix = coerce_numeric_matrix(matrix)
    raw_columns = [col for col in matrix.columns if col != "feature_id"]
    column_map, mapping_mode = map_matrix_columns(raw_columns, sdrf_rows)

    renamed = matrix.rename(columns=column_map)
    usable_columns = []
    for raw_column in raw_columns:
        mapped_name = column_map.get(raw_column)
        if mapped_name and mapped_name not in usable_columns:
            usable_columns.append(mapped_name)
    expr = renamed[["feature_id"] + usable_columns].copy()

    comparison_rows = []
    prepared_count = 0
    for row in comparisons:
        control_samples = split_sample_ids(row["control_sample_ids"])
        case_samples = split_sample_ids(row["case_sample_ids"])
        if not all(sample in expr.columns for sample in control_samples + case_samples):
            comparison_rows.append(
                {
                    "comparison_id": f"{dataset_id}__{row['comparison_type']}__{row['control_values']}__{row['case_values']}",
                    "status": "skipped_missing_mapped_samples",
                    "control_present": str(sum(sample in expr.columns for sample in control_samples)),
                    "case_present": str(sum(sample in expr.columns for sample in case_samples)),
                }
            )
            continue

        comparison_id = "__".join(
            [
                dataset_id,
                row["comparison_type"],
                re.sub(r"[^A-Za-z0-9]+", "_", row["control_values"]).strip("_")[:60] or "control",
                re.sub(r"[^A-Za-z0-9]+", "_", row["case_values"]).strip("_")[:60] or "case",
            ]
        )
        class_path = os.path.join(CLASS_DIR, f"{comparison_id}.tsv")
        class_rows = [{"sample_id": sample, "group": "control"} for sample in control_samples]
        class_rows.extend({"sample_id": sample, "group": "case"} for sample in case_samples)
        write_tsv(class_path, class_rows, ["sample_id", "group"])
        comparison_rows.append(
            {
                "comparison_id": comparison_id,
                "status": "prepared",
                "control_present": str(len(control_samples)),
                "case_present": str(len(case_samples)),
            }
        )
        prepared_count += 1

    if prepared_count == 0:
        raise ValueError("No comparison retained after sample mapping")

    expr_path = os.path.join(EXPR_DIR, f"{dataset_id}.tsv.gz")
    with gzip.open(expr_path, "wt", encoding="utf-8", newline="") as fh:
        expr.to_csv(fh, sep="\t", index=False)

    return {
        "dataset_id": dataset_id,
        "technology_category": comparisons[0]["technology_category"],
        "comparison_count_total": str(len(comparisons)),
        "comparison_count_prepared": str(prepared_count),
        "expression_path": expr_path,
        "source_zip": source_zip,
        "parser_mode": parser_mode,
        "mapping_mode": mapping_mode,
        "matrix_samples": str(len(usable_columns)),
        "matrix_features": str(expr.shape[0]),
    }, comparison_rows


def main():
    os.makedirs(EXPR_DIR, exist_ok=True)
    os.makedirs(CLASS_DIR, exist_ok=True)

    readiness_rows = read_tsv(READINESS_PATH)
    ready_dataset_ids = {
        row["dataset_id"]
        for row in readiness_rows
        if row["deg_readiness"] in {"ready_count_or_counts_merge", "ready_expression_matrix_like"}
    }
    comparison_rows = read_tsv(STRICT_PATH)
    comparisons_by_dataset = defaultdict(list)
    for row in comparison_rows:
        if row["dataset_id"] in ready_dataset_ids:
            comparisons_by_dataset[row["dataset_id"]].append(row)

    manifest_rows = read_existing_tsv(MANIFEST_PATH)
    comparison_manifest_rows = read_existing_tsv(COMPARISON_MANIFEST_PATH)
    manifest_by_dataset = {row["dataset_id"]: row for row in manifest_rows}
    existing_prepared = {row["dataset_id"] for row in manifest_rows if row.get("status") == "prepared"}

    if not manifest_rows:
        for name in os.listdir(EXPR_DIR):
            if not name.endswith(".tsv.gz"):
                continue
            dataset_id = name.replace(".tsv.gz", "")
            if dataset_id not in comparisons_by_dataset:
                continue
            class_count = len([x for x in os.listdir(CLASS_DIR) if x.startswith(dataset_id + "__") and x.endswith(".tsv")])
            manifest_by_dataset[dataset_id] = {
                "dataset_id": dataset_id,
                "technology_category": comparisons_by_dataset[dataset_id][0]["technology_category"],
                "comparison_count_total": str(len(comparisons_by_dataset[dataset_id])),
                "comparison_count_prepared": str(class_count),
                "expression_path": os.path.join(EXPR_DIR, name),
                "source_zip": "",
                "parser_mode": "",
                "mapping_mode": "existing",
                "matrix_samples": "0",
                "matrix_features": "0",
                "status": "prepared",
                "error": "",
            }
            existing_prepared.add(dataset_id)

    limit_text = os.environ.get("MTAB_PREP_MAX_DATASETS", "").strip()
    dataset_limit = int(limit_text) if limit_text.isdigit() else 0
    processed_this_run = 0

    for dataset_id in sorted(comparisons_by_dataset):
        if dataset_id in existing_prepared:
            continue
        if dataset_limit and processed_this_run >= dataset_limit:
            break
        try:
            dataset_manifest, comparison_status_rows = prepare_dataset_inputs(dataset_id, comparisons_by_dataset[dataset_id])
            dataset_manifest["status"] = "prepared"
            dataset_manifest["error"] = ""
            manifest_by_dataset[dataset_id] = dataset_manifest
        except Exception as exc:
            manifest_by_dataset[dataset_id] = {
                "dataset_id": dataset_id,
                "technology_category": comparisons_by_dataset[dataset_id][0]["technology_category"],
                "comparison_count_total": str(len(comparisons_by_dataset[dataset_id])),
                "comparison_count_prepared": "0",
                "expression_path": "",
                "source_zip": "",
                "parser_mode": "",
                "mapping_mode": "",
                "matrix_samples": "0",
                "matrix_features": "0",
                "status": "failed",
                "error": str(exc),
            }
            comparison_status_rows = []
        comparison_manifest_rows = [row for row in comparison_manifest_rows if row["dataset_id"] != dataset_id]
        for row in comparison_status_rows:
            row["dataset_id"] = dataset_id
            comparison_manifest_rows.append(row)
        processed_this_run += 1

        manifest_rows = sorted(manifest_by_dataset.values(), key=lambda r: r["dataset_id"])
        write_tsv(
            MANIFEST_PATH,
            manifest_rows,
            [
                "dataset_id",
                "technology_category",
                "comparison_count_total",
                "comparison_count_prepared",
                "expression_path",
                "source_zip",
                "parser_mode",
                "mapping_mode",
                "matrix_samples",
                "matrix_features",
                "status",
                "error",
            ],
        )
        write_tsv(
            COMPARISON_MANIFEST_PATH,
            comparison_manifest_rows,
            ["dataset_id", "comparison_id", "status", "control_present", "case_present"],
        )

    manifest_rows = sorted(manifest_by_dataset.values(), key=lambda r: r["dataset_id"])
    summary_counter = Counter()
    for row in manifest_rows:
        if row["status"] == "prepared":
            summary_counter[f"prepared::{row['technology_category']}::{row['mapping_mode']}"] += 1
        else:
            summary_counter[f"failed::{row['technology_category']}"] += 1
    summary_rows = []
    for metric, count in sorted(summary_counter.items()):
        summary_rows.append({"metric": metric, "count": str(count)})

    write_tsv(
        MANIFEST_PATH,
        manifest_rows,
        [
            "dataset_id",
            "technology_category",
            "comparison_count_total",
            "comparison_count_prepared",
            "expression_path",
            "source_zip",
            "parser_mode",
            "mapping_mode",
            "matrix_samples",
            "matrix_features",
            "status",
            "error",
        ],
    )
    write_tsv(
        COMPARISON_MANIFEST_PATH,
        comparison_manifest_rows,
        ["dataset_id", "comparison_id", "status", "control_present", "case_present"],
    )
    write_tsv(SUMMARY_PATH, summary_rows, ["metric", "count"])

    print("datasets_ready_target", len(comparisons_by_dataset))
    print("datasets_prepared", sum(1 for row in manifest_rows if row["status"] == "prepared"))
    print("datasets_failed", sum(1 for row in manifest_rows if row["status"] == "failed"))
    print("comparisons_prepared", sum(int(row["comparison_count_prepared"]) for row in manifest_rows if row["status"] == "prepared"))
    print(MANIFEST_PATH)
    print(SUMMARY_PATH)


if __name__ == "__main__":
    main()
