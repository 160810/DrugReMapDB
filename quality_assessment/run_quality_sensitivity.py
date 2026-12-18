from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
QUALITY_DIR = ROOT / "quality_assessment"
sys.path.insert(0, str(QUALITY_DIR))

from build_unit_quality_assessment import (
    INPUT,
    as_bool,
    as_float,
    benchmark_context_quality,
    benchmark_context_score,
    cap01,
    overall_quality_score,
    rounded,
    sample_quality,
    sample_score,
)


BASE = ROOT / "outputs/quality"
SETTINGS = QUALITY_DIR / "sensitivity_settings.tsv"
SUMMARY_OUT = BASE / "quality_sensitivity_summary.tsv"
UNIT_OUT = BASE / "quality_sensitivity_unit_labels.tsv"
OVERLAP_OUT = BASE / "quality_sensitivity_high_overlap.tsv"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def deg_signal_quality(row: dict[str, str], setting: dict[str, str]) -> str:
    n_valid = as_float(row.get("n_valid_logfc"))
    n_deg = as_float(row.get("n_significant_fdr_0_05"))
    balance = as_float(row.get("up_down_balance_fdr"))
    if n_valid >= 10000 and n_deg >= as_float(setting["deg_high_n"]) and balance >= as_float(setting["deg_high_balance"]):
        return "high"
    if n_valid >= as_float(setting["deg_medium_valid_logfc"]) and n_deg >= as_float(setting["deg_medium_n"]):
        return "medium"
    return "low"


def deg_signal_score(row: dict[str, str], setting: dict[str, str]) -> float:
    valid_score = cap01(as_float(row.get("n_valid_logfc")) / 10000.0)
    deg_score = cap01(as_float(row.get("n_significant_fdr_0_05")) / as_float(setting["score_deg_high_n"]))
    balance_score = cap01(as_float(row.get("up_down_balance_fdr")) / as_float(setting["deg_high_balance"]))
    return rounded((valid_score + deg_score + balance_score) / 3.0)


def algorithm_input_quality(row: dict[str, str], setting: dict[str, str]) -> str:
    overlap = as_float(row.get("median_gene_overlap_ratio"))
    n_alg = as_float(row.get("applicable_algorithm_n"))
    if overlap >= as_float(setting["overlap_high"]) and n_alg >= as_float(setting["alg_high_n"]):
        return "high"
    if overlap >= as_float(setting["overlap_medium"]) and n_alg >= as_float(setting["alg_medium_n"]):
        return "medium"
    return "low"


def algorithm_input_score(row: dict[str, str], setting: dict[str, str]) -> float:
    overlap_score = cap01(as_float(row.get("median_gene_overlap_ratio")) / as_float(setting["score_overlap_high"]))
    algorithm_score = cap01(as_float(row.get("applicable_algorithm_n")) / as_float(setting["alg_high_n"]))
    return rounded((overlap_score + algorithm_score) / 2.0)


def overall_quality(deg_q: str, sample_q: str, alg_q: str, context_q: str) -> str:
    if context_q == "low":
        return "not_primary_benchmark"
    if "low" in {deg_q, sample_q, alg_q}:
        return "low"
    high_count = sum(q == "high" for q in [deg_q, sample_q, alg_q])
    if high_count >= 2:
        return "high"
    return "medium"


def jaccard(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return 1.0
    return len(a & b) / len(a | b)


def main() -> None:
    BASE.mkdir(parents=True,exist_ok=True)
    rows = read_tsv(INPUT)
    settings = read_tsv(SETTINGS)
    unit_rows: list[dict[str, object]] = []
    high_sets: dict[str, set[str]] = {}
    summary_rows: list[dict[str, object]] = []

    for setting in settings:
        setting_name = setting["setting"]
        counts = Counter()
        deg_counts = Counter()
        sample_counts = Counter()
        alg_counts = Counter()
        context_counts = Counter()
        source_high = Counter()
        category_high = Counter()
        scores: list[float] = []
        high_units: set[str] = set()

        for row in rows:
            sample_s = sample_score(row)
            deg_s = deg_signal_score(row, setting)
            alg_s = algorithm_input_score(row, setting)
            context_q = benchmark_context_quality(row)
            context_s = benchmark_context_score(context_q, as_bool(row.get("has_external_validation")))
            sample_q = sample_quality(row)
            deg_q = deg_signal_quality(row, setting)
            alg_q = algorithm_input_quality(row, setting)
            overall_q = overall_quality(deg_q, sample_q, alg_q, context_q)
            overall_s = overall_quality_score(sample_s, deg_s, alg_s, context_s)

            counts[overall_q] += 1
            deg_counts[deg_q] += 1
            sample_counts[sample_q] += 1
            alg_counts[alg_q] += 1
            context_counts[context_q] += 1
            scores.append(overall_s)
            if overall_q == "high":
                high_units.add(row["unit_id"])
                source_high[row.get("source", "")] += 1
                category_high[row.get("data_category", "")] += 1

            unit_rows.append(
                {
                    "setting": setting_name,
                    "unit_id": row.get("unit_id", ""),
                    "source": row.get("source", ""),
                    "dataset_id": row.get("dataset_id", ""),
                    "data_category": row.get("data_category", ""),
                    "sample_quality": sample_q,
                    "deg_signal_quality": deg_q,
                    "algorithm_input_quality": alg_q,
                    "benchmark_context_quality": context_q,
                    "overall_quality": overall_q,
                    "overall_quality_score": overall_s,
                }
            )

        high_sets[setting_name] = high_units
        scores_sorted = sorted(scores)
        median_score = scores_sorted[len(scores_sorted) // 2] if scores_sorted else 0
        summary_rows.append(
            {
                "setting": setting_name,
                "n_units": len(rows),
                "n_high": counts["high"],
                "n_medium": counts["medium"],
                "n_low": counts["low"],
                "n_not_primary_benchmark": counts["not_primary_benchmark"],
                "median_overall_quality_score": rounded(median_score),
                "n_deg_high": deg_counts["high"],
                "n_deg_medium": deg_counts["medium"],
                "n_deg_low": deg_counts["low"],
                "n_algorithm_input_high": alg_counts["high"],
                "n_algorithm_input_medium": alg_counts["medium"],
                "n_algorithm_input_low": alg_counts["low"],
                "high_units_by_source": ";".join(f"{k}:{v}" for k, v in sorted(source_high.items())),
                "high_units_by_data_category": ";".join(f"{k}:{v}" for k, v in sorted(category_high.items())),
            }
        )

    with UNIT_OUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(unit_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(unit_rows)

    with SUMMARY_OUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)

    overlap_rows = []
    names = [s["setting"] for s in settings]
    for i, left in enumerate(names):
        for right in names[i + 1 :]:
            overlap_rows.append(
                {
                    "setting_a": left,
                    "setting_b": right,
                    "n_high_a": len(high_sets[left]),
                    "n_high_b": len(high_sets[right]),
                    "n_intersection": len(high_sets[left] & high_sets[right]),
                    "n_union": len(high_sets[left] | high_sets[right]),
                    "jaccard_high_units": rounded(jaccard(high_sets[left], high_sets[right])),
                }
            )

    with OVERLAP_OUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(overlap_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(overlap_rows)

    print(f"Wrote {SUMMARY_OUT}")
    print(f"Wrote {UNIT_OUT}")
    print(f"Wrote {OVERLAP_OUT}")


if __name__ == "__main__":
    main()
