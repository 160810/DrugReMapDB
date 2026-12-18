from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
QA_DIR = ROOT / 'outputs/quality'
OUT_DIR = QA_DIR
def label_from_score(score: float) -> str:
    if pd.isna(score):
        return "unknown"
    if score >= 0.80:
        return "low_noise_risk"
    if score >= 0.55:
        return "moderate_noise_risk"
    return "high_noise_risk"


def risk_flags(row: pd.Series) -> str:
    flags: list[str] = []
    min_n = row["min_group_n"]
    balance = row["sample_balance_ratio"]
    sig_prop = row["significant_deg_proportion"]
    updown = row["up_down_balance_fdr"]
    overlap = row["median_gene_overlap_ratio"]

    if pd.notna(min_n) and min_n < 3:
        flags.append("very_small_group_size")
    elif pd.notna(min_n) and min_n < 5:
        flags.append("small_group_size")
    if pd.notna(balance) and balance < 0.30:
        flags.append("severe_case_control_imbalance")
    elif pd.notna(balance) and balance < 0.50:
        flags.append("case_control_imbalance")

    if pd.isna(sig_prop) or sig_prop == 0:
        flags.append("no_significant_deg_signal")
    elif sig_prop < 0.001:
        flags.append("very_sparse_deg_signal")
    elif sig_prop > 0.60:
        flags.append("very_broad_deg_signal")

    if pd.notna(updown) and updown < 0.10 and row["n_significant_fdr_0_05"] >= 50:
        flags.append("strong_up_down_directional_imbalance")

    if pd.notna(overlap) and overlap < 0.10:
        flags.append("low_algorithm_gene_space_overlap")

    return ";".join(flags) if flags else "no_major_noise_risk_flag"


def sample_variability_score(df: pd.DataFrame) -> pd.Series:
    min_n = df[["n_group_a", "n_group_b"]].min(axis=1)
    max_n = df[["n_group_a", "n_group_b"]].max(axis=1)
    balance = min_n / max_n.replace(0, np.nan)

    size_score = np.select(
        [min_n >= 20, min_n >= 10, min_n >= 5, min_n >= 3],
        [1.0, 0.85, 0.65, 0.45],
        default=0.20,
    )
    balance_score = balance.clip(lower=0, upper=1).fillna(0.25)
    return pd.Series(0.70 * size_score + 0.30 * balance_score, index=df.index)


def deg_noise_score(df: pd.DataFrame) -> pd.Series:
    valid = df["n_valid_logfc"].replace(0, np.nan)
    sig_prop = (df["n_significant_fdr_0_05"] / valid).replace([np.inf, -np.inf], np.nan)
    balance = df["up_down_balance_fdr"].fillna(0)

    sig_count = df["n_significant_fdr_0_05"].fillna(0)
    count_score = np.select(
        [sig_count >= 500, sig_count >= 200, sig_count >= 50, sig_count > 0],
        [1.0, 0.85, 0.65, 0.40],
        default=0.15,
    )
    # Very broad signatures may reflect strong biology, but as a noise-risk proxy they get a small penalty.
    broad_penalty = np.where(sig_prop.fillna(0) > 0.60, 0.85, 1.0)
    balance_score = np.select(
        [balance >= 0.35, balance >= 0.20, balance >= 0.10, balance > 0],
        [1.0, 0.80, 0.55, 0.35],
        default=0.25,
    )
    return pd.Series((0.65 * count_score + 0.35 * balance_score) * broad_penalty, index=df.index)


def platform_source_score(df: pd.DataFrame) -> pd.Series:
    source_score = df["source"].map({"tcga": 0.95, "geo": 0.80, "arrayexpress": 0.80}).fillna(0.70)
    platform_present = df["platform"].notna() & (df["platform"].astype(str).str.strip() != "")
    platform_score = np.where(platform_present, 0.90, 0.65)
    return pd.Series(0.50 * source_score + 0.50 * platform_score, index=df.index)


def downstream_instability_score(df: pd.DataFrame) -> pd.Series:
    overlap = df["median_gene_overlap_ratio"].fillna(0)
    alg_n = df["applicable_algorithm_n"].fillna(0)
    overlap_score = np.select(
        [overlap >= 0.30, overlap >= 0.20, overlap >= 0.10, overlap > 0],
        [1.0, 0.80, 0.55, 0.35],
        default=0.15,
    )
    alg_score = np.select(
        [alg_n >= 4, alg_n >= 3, alg_n >= 1],
        [1.0, 0.75, 0.45],
        default=0.10,
    )
    return pd.Series(0.70 * overlap_score + 0.30 * alg_score, index=df.index)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    q = pd.read_csv(QA_DIR / "unit_quality.tsv", sep="\t")
    units = pd.read_csv(ROOT / "tables/Table_S7_technical_readiness.tsv", sep="\t")
    platform = units[["unit_id", "platform", "benchmark_use_class", "benchmark_use_reason"]].drop_duplicates("unit_id")

    df = q.merge(platform, on="unit_id", how="left")
    df["min_group_n"] = df[["n_group_a", "n_group_b"]].min(axis=1)
    df["max_group_n"] = df[["n_group_a", "n_group_b"]].max(axis=1)
    df["sample_balance_ratio"] = (df["min_group_n"] / df["max_group_n"].replace(0, np.nan)).round(4)
    df["significant_deg_proportion"] = (
        df["n_significant_fdr_0_05"] / df["n_valid_logfc"].replace(0, np.nan)
    ).replace([np.inf, -np.inf], np.nan).round(6)

    df["sample_variability_score"] = sample_variability_score(df).round(4)
    df["deg_noise_proxy_score"] = deg_noise_score(df).round(4)
    df["platform_source_variability_score"] = platform_source_score(df).round(4)
    df["downstream_instability_score"] = downstream_instability_score(df).round(4)
    df["noise_variability_score"] = (
        0.30 * df["sample_variability_score"]
        + 0.35 * df["deg_noise_proxy_score"]
        + 0.15 * df["platform_source_variability_score"]
        + 0.20 * df["downstream_instability_score"]
    ).round(4)
    df["noise_variability_label"] = df["noise_variability_score"].map(label_from_score)
    df["noise_risk_flags"] = df.apply(risk_flags, axis=1)

    out_cols = [
        "unit_id",
        "source",
        "dataset_id",
        "disease_id",
        "disease_label",
        "data_category",
        "platform",
        "n_group_a",
        "n_group_b",
        "min_group_n",
        "sample_balance_ratio",
        "n_valid_logfc",
        "n_significant_fdr_0_05",
        "significant_deg_proportion",
        "n_up_fdr_0_05",
        "n_down_fdr_0_05",
        "up_down_balance_fdr",
        "median_gene_overlap_ratio",
        "applicable_algorithm_n",
        "sample_variability_score",
        "deg_noise_proxy_score",
        "platform_source_variability_score",
        "downstream_instability_score",
        "noise_variability_score",
        "noise_variability_label",
        "noise_risk_flags",
        "overall_quality",
        "overall_quality_score",
        "benchmark_recommendation",
    ]
    unit_noise = df[out_cols].copy()
    unit_noise.to_csv(OUT_DIR / "noise.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
