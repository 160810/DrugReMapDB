import csv
import gzip
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind


BASE_DIR = (Path(__file__).resolve().parents[2] / 'work') / "arrayexpress/deg_work/geo_like_inputs"
MANIFEST_PATH = BASE_DIR / "mtab_geo_like_input_manifest.tsv"
EXPR_DIR = BASE_DIR / "expression"
CLASS_DIR = BASE_DIR / "class"
OUTPUT_DIR = (Path(__file__).resolve().parents[2] / 'work') / "arrayexpress/deg_work/geo_like_deg_results"
OUTPUT_DIR.mkdir(exist_ok=True)

RUN_LOG = OUTPUT_DIR / "deg_run_log.tsv"
QC_LOG = OUTPUT_DIR / "deg_qc_log.tsv"
SUMMARY_PATH = OUTPUT_DIR / "deg_summary.tsv"
MIN_GROUP_SIZE = 3


def bh_adjust(pvals: np.ndarray) -> np.ndarray:
    pvals = np.asarray(pvals, dtype=float)
    out = np.full_like(pvals, np.nan)
    mask = np.isfinite(pvals)
    if not mask.any():
        return out
    valid = pvals[mask]
    order = np.argsort(valid)
    ranked = valid[order]
    n = len(ranked)
    adjusted = np.empty(n, dtype=float)
    cumulative = 1.0
    for i in range(n - 1, -1, -1):
        rank = i + 1
        value = ranked[i] * n / rank
        cumulative = min(cumulative, value)
        adjusted[i] = cumulative
    adjusted = np.clip(adjusted, 0.0, 1.0)
    restored = np.empty(n, dtype=float)
    restored[order] = adjusted
    out[mask] = restored
    return out


def read_manifest():
    with open(MANIFEST_PATH, "r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return [row for row in rows if row["status"] == "prepared"]


def read_expression(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", compression="gzip", low_memory=False)
    df = df.rename(columns={df.columns[0]: "feature_id"}).copy()
    for col in df.columns[1:]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(axis=0, how="all", subset=df.columns[1:])
    return df.set_index("feature_id")


def read_class_files(dataset_id: str):
    rows = []
    for class_path in sorted(CLASS_DIR.glob(f"{dataset_id}__*.tsv")):
        class_df = pd.read_csv(class_path, sep="\t")
        rows.append((class_path, class_df))
    return rows


def compute_deg(expr: pd.DataFrame, control_samples: list[str], case_samples: list[str]) -> pd.DataFrame:
    control = [s for s in control_samples if s in expr.columns]
    case = [s for s in case_samples if s in expr.columns]
    if len(control) < MIN_GROUP_SIZE or len(case) < MIN_GROUP_SIZE:
        return pd.DataFrame()

    sub = expr[control + case].copy()
    arr_control = sub[control].to_numpy(dtype=float)
    arr_case = sub[case].to_numpy(dtype=float)
    t_res = ttest_ind(arr_case, arr_control, axis=1, equal_var=False, nan_policy="omit")
    pvals = np.asarray(t_res.pvalue, dtype=float)
    mean_control = np.nanmean(arr_control, axis=1)
    mean_case = np.nanmean(arr_case, axis=1)
    log2_fc = mean_case - mean_control
    fc = np.power(2.0, np.clip(log2_fc, -50, 50))
    fdr = bh_adjust(pvals)
    res = pd.DataFrame(
        {
            "feature_id": sub.index.astype(str),
            "log2FC": log2_fc,
            "FC": fc,
            "P": pvals,
            "FDR": fdr,
            "mean_control": mean_control,
            "mean_case": mean_case,
        }
    )
    res = res.replace([np.inf, -np.inf], np.nan)
    return res


def main():
    manifest_rows = read_manifest()
    run_rows = []
    qc_rows = []
    summary_rows = []

    for dataset_row in manifest_rows:
        dataset_id = dataset_row["dataset_id"]
        try:
            expr_path = Path(dataset_row["expression_path"])
            if not expr_path.exists():
                raise FileNotFoundError("expression_missing")

            expr = read_expression(expr_path)
            class_pairs = read_class_files(dataset_id)
            if not class_pairs:
                raise FileNotFoundError("class_missing")

            dataset_out_dir = OUTPUT_DIR / dataset_id
            dataset_out_dir.mkdir(exist_ok=True)
            completed = 0

            for class_path, class_df in class_pairs:
                comparison_id = class_path.stem
                control_samples = class_df.loc[class_df["group"] == "control", "sample_id"].astype(str).tolist()
                case_samples = class_df.loc[class_df["group"] == "case", "sample_id"].astype(str).tolist()
                deg = compute_deg(expr, control_samples, case_samples)
                if deg.empty:
                    qc_rows.append(
                        {
                            "dataset_id": dataset_id,
                            "comparison_id": comparison_id,
                            "status": "skip",
                            "reason": "insufficient_matched_samples",
                            "rows": "0",
                            "unique_p": "0",
                            "unique_fdr": "0",
                        }
                    )
                    continue

                unique_p = int(pd.Series(np.round(deg["P"].to_numpy(dtype=float), 12)).nunique(dropna=True))
                unique_fdr = int(pd.Series(np.round(deg["FDR"].to_numpy(dtype=float), 12)).nunique(dropna=True))
                qc_status = "ok"
                reason = ""
                if unique_p <= 1:
                    qc_status = "warn"
                    reason = "identical_pvalues"
                elif unique_fdr <= 1:
                    qc_status = "warn"
                    reason = "identical_fdr"

                out_path = dataset_out_dir / f"{comparison_id}_DEG.tsv"
                deg.to_csv(out_path, sep="\t", index=False)
                qc_rows.append(
                    {
                        "dataset_id": dataset_id,
                        "comparison_id": comparison_id,
                        "status": qc_status,
                        "reason": reason,
                        "rows": str(len(deg)),
                        "unique_p": str(unique_p),
                        "unique_fdr": str(unique_fdr),
                    }
                )
                completed += 1

            run_rows.append(
                {
                    "dataset_id": dataset_id,
                    "status": "ok" if completed else "failed",
                    "reason": "" if completed else "no_comparison_completed",
                    "comparison_count": str(completed),
                }
            )
            summary_rows.append(
                {
                    "dataset_id": dataset_id,
                    "technology_category": dataset_row["technology_category"],
                    "prepared_comparisons": dataset_row["comparison_count_prepared"],
                    "completed_comparisons": str(completed),
                }
            )
        except Exception as exc:
            run_rows.append(
                {
                    "dataset_id": dataset_id,
                    "status": "failed",
                    "reason": str(exc),
                    "comparison_count": "0",
                }
            )
            summary_rows.append(
                {
                    "dataset_id": dataset_id,
                    "technology_category": dataset_row["technology_category"],
                    "prepared_comparisons": dataset_row["comparison_count_prepared"],
                    "completed_comparisons": "0",
                }
            )

    pd.DataFrame(run_rows).to_csv(RUN_LOG, sep="\t", index=False)
    pd.DataFrame(qc_rows).to_csv(QC_LOG, sep="\t", index=False)
    pd.DataFrame(summary_rows).to_csv(SUMMARY_PATH, sep="\t", index=False)
    print("datasets", len(manifest_rows))
    print("completed_datasets", sum(1 for row in run_rows if row["status"] == "ok"))
    print("completed_comparisons", sum(int(row["comparison_count"]) for row in run_rows))
    print(RUN_LOG)
    print(QC_LOG)
    print(SUMMARY_PATH)


if __name__ == "__main__":
    main()
