from __future__ import annotations

import csv
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / 'tables/Table_S7_technical_readiness.tsv'
OUTPUT = ROOT / 'outputs/quality/unit_quality.tsv'
def as_float(value: object) -> float:
    try:
        text = str(value or "").strip()
        return float(text) if text else 0.0
    except ValueError:
        return 0.0


def as_bool(value: object) -> bool:
    return str(value).strip().casefold() in {"true", "1", "yes", "y", "t"}


def cap01(value: float) -> float:
    return max(0.0, min(1.0, value))


def rounded(value: float) -> float:
    return round(value, 4)


def is_mouse_unit(unit_id: str) -> bool:
    """Read the species field in the identifier, never a comparison label such as MM."""
    return re.match(r"^CMP_(?:GEO|AE)_MM_", unit_id.upper()) is not None


def sample_thresholds(row: dict[str, str]) -> tuple[float, float, str]:
    source = str(row.get("source", "")).lower()
    unit_id = str(row.get("unit_id", "")).upper()
    category = str(row.get("data_category", ""))
    category_l = category.lower()

    if "drug_treated" in category_l:
        return 6.0, 3.0, "drug_treated_or_perturbation"
    if is_mouse_unit(unit_id) or "mouse" in category_l:
        return 6.0, 3.0, "mouse_ortholog_mapped"
    if category == "TCGA_disease_vs_normal":
        return 20.0, 10.0, "tcga_tumor_normal"
    if source == "tcga" and any(token in category for token in ["TCGA_stage", "TCGA_subtype", "TCGA_survival"]):
        return 15.0, 8.0, "tcga_stratification"
    if category in {"GEO_disease_vs_control", "ArrayExpress_disease_vs_control"}:
        return 10.0, 5.0, "human_disease_control"
    if "disease" in category_l or "phenotype" in category_l:
        return 10.0, 5.0, "other_disease_or_phenotype"
    return 10.0, 5.0, "default"


def sample_score(row: dict[str, str]) -> float:
    min_group = min(as_float(row.get("n_group_a")), as_float(row.get("n_group_b")))
    high_threshold, _, _ = sample_thresholds(row)
    return rounded(cap01(min_group / high_threshold))


def deg_signal_score(row: dict[str, str]) -> float:
    valid_score = cap01(as_float(row.get("n_valid_logfc")) / 10000.0)
    deg_score = cap01(as_float(row.get("n_significant_fdr_0_05")) / 200.0)
    balance_score = cap01(as_float(row.get("up_down_balance_fdr")) / 0.25)
    return rounded((valid_score + deg_score + balance_score) / 3.0)


def algorithm_input_score(row: dict[str, str]) -> float:
    overlap_score = cap01(as_float(row.get("median_gene_overlap_ratio")) / 0.30)
    algorithm_score = cap01(as_float(row.get("applicable_algorithm_n")) / 4.0)
    return rounded((overlap_score + algorithm_score) / 2.0)


def benchmark_context_score(context_q: str, has_external_validation: bool) -> float:
    base = {"high": 1.0, "medium": 0.6, "low": 0.2}.get(context_q, 0.0)
    if has_external_validation:
        base += 0.1
    return rounded(cap01(base))


def overall_quality_score(sample_s: float, deg_s: float, alg_s: float, context_s: float) -> float:
    score = 0.25 * sample_s + 0.35 * deg_s + 0.25 * alg_s + 0.15 * context_s
    return rounded(score)


def deg_signal_quality(row: dict[str, str]) -> str:
    n_valid = as_float(row.get("n_valid_logfc"))
    n_deg = as_float(row.get("n_significant_fdr_0_05"))
    balance = as_float(row.get("up_down_balance_fdr"))
    if n_valid >= 10000 and n_deg >= 200 and balance >= 0.25:
        return "high"
    if n_valid >= 1000 and n_deg >= 50:
        return "medium"
    return "low"


def sample_quality(row: dict[str, str]) -> str:
    min_group = min(as_float(row.get("n_group_a")), as_float(row.get("n_group_b")))
    high_threshold, medium_threshold, _ = sample_thresholds(row)
    if min_group >= high_threshold:
        return "high"
    if min_group >= medium_threshold:
        return "medium"
    return "low"


def algorithm_input_quality(row: dict[str, str]) -> str:
    overlap = as_float(row.get("median_gene_overlap_ratio"))
    n_alg = as_float(row.get("applicable_algorithm_n"))
    if overlap >= 0.30 and n_alg >= 4:
        return "high"
    if overlap >= 0.10 and n_alg >= 2:
        return "medium"
    return "low"


def benchmark_context_quality(row: dict[str, str]) -> str:
    source = str(row.get("source", "")).lower()
    unit_id = str(row.get("unit_id", "")).upper()
    category = str(row.get("data_category", ""))
    category_l = category.lower()

    if "drug_treated" in category_l:
        return "low"
    if is_mouse_unit(unit_id) or "mouse" in category_l:
        return "medium"
    if category in {"GEO_disease_vs_control", "ArrayExpress_disease_vs_control"}:
        return "high"
    if category == "TCGA_disease_vs_normal":
        return "high"
    if source == "tcga" and any(token in category for token in ["TCGA_stage", "TCGA_subtype", "TCGA_survival"]):
        return "medium"
    if "disease" in category_l or "phenotype" in category_l:
        return "medium"
    return "low"


def overall_quality(deg_q: str, sample_q: str, alg_q: str, context_q: str) -> str:
    if context_q == "low":
        return "not_primary_benchmark"
    if "low" in {deg_q, sample_q, alg_q}:
        return "low"
    high_count = sum(q == "high" for q in [deg_q, sample_q, alg_q])
    if high_count >= 2:
        return "high"
    return "medium"


def reason(row: dict[str, str], deg_q: str, sample_q: str, alg_q: str, context_q: str, overall_q: str) -> str:
    parts = [
        f"DEG signal={deg_q}",
        f"sample size={sample_q}",
        f"algorithm input={alg_q}",
        f"benchmark context={context_q}",
    ]
    if as_bool(row.get("has_external_validation")):
        parts.append("external validation reference available")
    else:
        parts.append("no external validation reference available")
    parts.append(f"overall={overall_q}")
    return "; ".join(parts)


def recommendation(overall_q: str, context_q: str) -> str:
    if overall_q == "high":
        return "Primary benchmark-ready unit"
    if overall_q == "medium":
        return "Secondary benchmark-usable unit"
    if overall_q == "low":
        return "Use with caution; suitable for QC or sensitivity analysis"
    if overall_q == "not_primary_benchmark":
        if context_q == "low":
            return "Algorithm-applicable or perturbation-like unit; do not use as primary disease benchmark"
    return "Needs manual review"


def main() -> None:
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with INPUT.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    out_rows: list[dict[str, object]] = []
    for row in rows:
        sample_s = sample_score(row)
        deg_s = deg_signal_score(row)
        alg_s = algorithm_input_score(row)
        deg_q = deg_signal_quality(row)
        sample_q = sample_quality(row)
        alg_q = algorithm_input_quality(row)
        context_q = benchmark_context_quality(row)
        context_s = benchmark_context_score(context_q, as_bool(row.get("has_external_validation")))
        overall_s = overall_quality_score(sample_s, deg_s, alg_s, context_s)
        overall_q = overall_quality(deg_q, sample_q, alg_q, context_q)
        sample_high_threshold, sample_medium_threshold, sample_rule = sample_thresholds(row)
        out_rows.append(
            {
                "unit_id": row.get("unit_id", ""),
                "source": row.get("source", ""),
                "dataset_id": row.get("dataset_id", ""),
                "disease_id": row.get("disease_id", ""),
                "disease_label": row.get("disease_label", ""),
                "data_category": row.get("data_category", ""),
                "n_group_a": row.get("n_group_a", ""),
                "n_group_b": row.get("n_group_b", ""),
                "sample_score": sample_s,
                "sample_quality": sample_q,
                "sample_rule": sample_rule,
                "sample_high_threshold": int(sample_high_threshold),
                "sample_medium_threshold": int(sample_medium_threshold),
                "n_valid_logfc": row.get("n_valid_logfc", ""),
                "n_significant_fdr_0_05": row.get("n_significant_fdr_0_05", ""),
                "n_up_fdr_0_05": row.get("n_up_fdr_0_05", ""),
                "n_down_fdr_0_05": row.get("n_down_fdr_0_05", ""),
                "up_down_balance_fdr": row.get("up_down_balance_fdr", ""),
                "deg_signal_score": deg_s,
                "deg_signal_quality": deg_q,
                "applicable_algorithm_n": row.get("applicable_algorithm_n", ""),
                "median_gene_overlap_ratio": row.get("median_gene_overlap_ratio", ""),
                "algorithm_input_score": alg_s,
                "algorithm_input_quality": alg_q,
                "has_external_validation": row.get("has_external_validation", ""),
                "benchmark_context_score": context_s,
                "benchmark_context_quality": context_q,
                "overall_quality_score": overall_s,
                "overall_quality": overall_q,
                "quality_reason": reason(row, deg_q, sample_q, alg_q, context_q, overall_q),
                "benchmark_recommendation": recommendation(overall_q, context_q),
            }
        )

    fieldnames = list(out_rows[0].keys()) if out_rows else []
    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"Wrote {OUTPUT}")
    print(f"Rows: {len(out_rows)}")


if __name__ == "__main__":
    main()
