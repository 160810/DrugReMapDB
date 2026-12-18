#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Build benchmark unit and algorithm-applicability tables.

This script does not modify the database schema. It reads the integrated schema
tables and DEG result table, then writes benchmark-ready summaries under
work/pipeline.

The focus is data x algorithm suitability, not candidate drug discovery.
"""

from __future__ import annotations

import argparse
import logging
import re
from pathlib import Path
from typing import Iterable, Optional

import numpy as np
import pandas as pd


ROOT = (Path(__file__).resolve().parents[1] / 'work')
SCHEMA_DIR = ROOT / "schema" / "tsv_templates"
PIPELINE_DIR = ROOT / "pipeline"
DEFAULT_OUT_DIR = PIPELINE_DIR / "benchmark_algorithm_applicability"

NEGATIVE_LABELS = {"", "/", "na", "normal", "control", "baseline", "none", "vehicle", "untreated", "nodrug"}
DRUG_TERMS = re.compile(
    r"(curcumin|celecoxib|imatinib|methotrexate|atorvastatin|infliximab|estradiol|"
    r"retinoic|dexamethasone|trastuzumab|pertuzumab|azacitidine|trabectedin|"
    r"pimecrolimus|drug|treated|untreated)",
    re.IGNORECASE,
)


ALGORITHMS = {
    "A1_reverse_correlation": "disease logFC + measured drug perturbation signatures",
    "A2_KS_GSEA_reversal": "disease up/down gene sets + ranked measured drug perturbation signatures",
    "A3_weighted_RGES_like": "weighted disease logFC/FDR signature + measured drug perturbation signatures",
    "A4_network_propagation": "disease genes + drug-target table, optionally PPI",
}


def setup_logger(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.StreamHandler(),
            logging.FileHandler(out_dir / "benchmark.log", encoding="utf-8"),
        ],
    )


def read_schema_table(schema_dir: Path, name: str) -> pd.DataFrame:
    return pd.read_csv(schema_dir / name, sep="\t", dtype=str, keep_default_na=False)


def normalize_bool(value: object) -> bool:
    return str(value).strip().upper() in {"TRUE", "T", "YES", "Y", "1"}


def normalize_label(value: object) -> str:
    return str(value).strip().casefold().replace(" ", "_")


def normalize_gene(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip().upper()


def split_gene_file(path: Optional[Path]) -> set[str]:
    if path is None:
        return set()
    df = pd.read_csv(path, sep=None, engine="python", dtype=str, keep_default_na=False)
    if df.empty:
        return set()
    gene_col = "gene" if "gene" in df.columns else df.columns[0]
    return {normalize_gene(x) for x in df[gene_col].tolist() if normalize_gene(x)}


def load_drug_signature_genes(path: Optional[Path]) -> tuple[set[str], int]:
    if path is None or not path.exists():
        return set(), 0
    df = pd.read_csv(path, sep=None, engine="python", dtype=str, keep_default_na=False, usecols=lambda c: c in {"drug_id", "gene"})
    if "drug_id" not in df.columns or "gene" not in df.columns:
        raise ValueError(f"Drug signatures must contain drug_id and gene columns: {path}")
    genes = {normalize_gene(x) for x in df["gene"].tolist() if normalize_gene(x)}
    return genes, int(df["drug_id"].nunique())


def load_target_genes(path: Optional[Path]) -> tuple[set[str], int]:
    if path is None or not path.exists():
        return set(), 0
    df = pd.read_csv(path, sep=None, engine="python", dtype=str, keep_default_na=False, usecols=lambda c: c in {"drug_id", "gene"})
    if "drug_id" not in df.columns or "gene" not in df.columns:
        raise ValueError(f"Drug targets must contain drug_id and gene columns: {path}")
    genes = {normalize_gene(x) for x in df["gene"].tolist() if normalize_gene(x)}
    return genes, int(df["drug_id"].nunique())


def build_unit_metadata(schema_dir: Path, organism: Optional[str]) -> pd.DataFrame:
    source = read_schema_table(schema_dir, "01_source_meta.tsv")
    cohort = read_schema_table(schema_dir, "03_cohort_meta.tsv")
    comp = read_schema_table(schema_dir, "06_comparison_meta.tsv")

    meta = (
        comp.merge(cohort, on="cohort_id", how="left", suffixes=("", "_cohort"))
        .merge(source, on="source_id", how="left", suffixes=("", "_source"))
    )
    meta = meta[
        meta["comparison_status"].str.casefold().eq("completed")
        & meta["comparison_type"].str.casefold().eq("differential_expression")
        & meta["included_in_analysis"].map(normalize_bool)
    ].copy()
    if organism:
        meta = meta[meta["organism"].str.casefold().eq(organism.casefold())].copy()

    meta["source"] = meta["source_type"].where(meta["source_type"].str.len() > 0, meta["source_name"])
    meta["dataset_id"] = meta["accession"].where(meta["accession"].str.len() > 0, meta["cohort_id"])
    meta["disease_id"] = meta["disease_name"].where(meta["disease_name"].str.len() > 0, meta["cohort_name"])
    meta["unit_id"] = meta["comparison_id"]
    meta["group_a_norm"] = meta["group_a_label"].map(normalize_label)
    meta["group_b_norm"] = meta["group_b_label"].map(normalize_label)
    meta["is_drug_like_comparison"] = meta["group_a_label"].map(lambda x: bool(DRUG_TERMS.search(str(x))))
    meta["data_category"] = meta.apply(classify_unit, axis=1)

    keep = [
        "unit_id",
        "comparison_id",
        "source",
        "dataset_id",
        "cohort_id",
        "disease_id",
        "comparison_name",
        "analysis_level",
        "group_a_label",
        "group_b_label",
        "n_group_a",
        "n_group_b",
        "organism",
        "platform",
        "data_type",
        "data_category",
        "is_drug_like_comparison",
        "comparison_note",
        "cohort_note",
    ]
    return meta[keep].drop_duplicates("unit_id")


def classify_unit(row: pd.Series) -> str:
    source = str(row.get("source_type", "")).casefold()
    comp_id = str(row.get("comparison_id", ""))
    analysis_level = str(row.get("analysis_level", "")).casefold()
    group_b = normalize_label(row.get("group_b_label", ""))
    group_a = str(row.get("group_a_label", ""))

    if DRUG_TERMS.search(group_a):
        return "drug_treated_vs_control"
    if source == "tcga" and group_b == "normal":
        if "stage" in analysis_level:
            return "TCGA_stage_vs_normal"
        if "subtype" in analysis_level or "anatomic" in analysis_level or "clinical" in analysis_level:
            return "TCGA_subtype_or_clinical_vs_normal"
        return "TCGA_disease_vs_normal"
    if source == "geo" and "_N_D" in comp_id:
        return "GEO_disease_vs_control"
    if source == "arrayexpress" and "disease_vs_control" in comp_id:
        return "ArrayExpress_disease_vs_control"
    if group_b in {"normal", "control", "baseline"}:
        return "other_disease_or_phenotype_vs_control"
    return "other_DEG_comparison"


def empty_stats() -> dict[str, object]:
    return {
        "n_genes": 0,
        "n_valid_logfc": 0,
        "n_fdr_available": 0,
        "n_significant_fdr_0_05": 0,
        "n_up_fdr_0_05": 0,
        "n_down_fdr_0_05": 0,
        "n_abs_lfc_ge_0_25": 0,
        "n_up_abs_lfc_ge_0_25": 0,
        "n_down_abs_lfc_ge_0_25": 0,
        "min_fdr": np.nan,
        "max_abs_logfc": np.nan,
        "gene_set": set(),
        "up_gene_set": set(),
        "down_gene_set": set(),
    }


def update_stats(stats: dict[str, dict[str, object]], chunk: pd.DataFrame, fdr_cutoff: float, lfc_cutoff: float) -> None:
    tmp = chunk.copy()
    gene = tmp["gene_symbol"].astype(str).str.strip()
    fallback = tmp["gene_id"].astype(str).str.strip()
    tmp["gene"] = gene.where(~gene.str.casefold().isin({"", "nan", "none"}), fallback).map(normalize_gene)
    tmp["logfc"] = pd.to_numeric(tmp["logfc"], errors="coerce")
    tmp["fdr"] = pd.to_numeric(tmp["fdr"], errors="coerce")
    tmp["fdr"] = tmp["fdr"].replace([np.inf, -np.inf], np.nan)
    finite = np.isfinite(tmp["logfc"].to_numpy(dtype=float))
    tmp = tmp[(tmp["gene"].str.len() > 0) & finite].copy()
    if tmp.empty:
        return

    tmp["abs_logfc"] = tmp["logfc"].abs()
    tmp["fdr_sig"] = tmp["fdr"].le(fdr_cutoff)
    tmp["lfc_sig"] = tmp["abs_logfc"].ge(lfc_cutoff)
    tmp["up_fdr"] = tmp["fdr_sig"] & tmp["logfc"].gt(0)
    tmp["down_fdr"] = tmp["fdr_sig"] & tmp["logfc"].lt(0)
    tmp["up_lfc"] = tmp["lfc_sig"] & tmp["logfc"].gt(0)
    tmp["down_lfc"] = tmp["lfc_sig"] & tmp["logfc"].lt(0)

    for comparison_id, g in tmp.groupby("comparison_id", sort=False):
        row = stats.setdefault(str(comparison_id), empty_stats())
        row["n_genes"] = int(row["n_genes"]) + int(g["gene"].nunique())
        row["n_valid_logfc"] = int(row["n_valid_logfc"]) + int(g["logfc"].notna().sum())
        row["n_fdr_available"] = int(row["n_fdr_available"]) + int(g["fdr"].notna().sum())
        row["n_significant_fdr_0_05"] = int(row["n_significant_fdr_0_05"]) + int(g["fdr_sig"].sum())
        row["n_up_fdr_0_05"] = int(row["n_up_fdr_0_05"]) + int(g["up_fdr"].sum())
        row["n_down_fdr_0_05"] = int(row["n_down_fdr_0_05"]) + int(g["down_fdr"].sum())
        row["n_abs_lfc_ge_0_25"] = int(row["n_abs_lfc_ge_0_25"]) + int(g["lfc_sig"].sum())
        row["n_up_abs_lfc_ge_0_25"] = int(row["n_up_abs_lfc_ge_0_25"]) + int(g["up_lfc"].sum())
        row["n_down_abs_lfc_ge_0_25"] = int(row["n_down_abs_lfc_ge_0_25"]) + int(g["down_lfc"].sum())
        row["gene_set"].update(g["gene"].tolist())
        row["up_gene_set"].update(g.loc[g["logfc"].gt(0), "gene"].tolist())
        row["down_gene_set"].update(g.loc[g["logfc"].lt(0), "gene"].tolist())

        min_fdr = g["fdr"].min(skipna=True)
        if pd.notna(min_fdr):
            row["min_fdr"] = float(min_fdr) if pd.isna(row["min_fdr"]) else min(float(row["min_fdr"]), float(min_fdr))
        max_abs = g["abs_logfc"].max(skipna=True)
        if pd.notna(max_abs):
            row["max_abs_logfc"] = float(max_abs) if pd.isna(row["max_abs_logfc"]) else max(float(row["max_abs_logfc"]), float(max_abs))


def iter_deg_chunks(deg_path: Path, comparison_ids: set[str], chunksize: int, max_chunks: Optional[int]) -> Iterable[pd.DataFrame]:
    usecols = ["comparison_id", "gene_symbol", "gene_id", "logfc", "fdr"]
    for i, chunk in enumerate(
        pd.read_csv(deg_path, sep="\t", dtype=str, keep_default_na=False, usecols=usecols, chunksize=chunksize),
        start=1,
    ):
        if max_chunks is not None and i > max_chunks:
            break
        chunk = chunk[chunk["comparison_id"].isin(comparison_ids)].copy()
        if not chunk.empty:
            yield chunk


def build_unit_stats(
    schema_dir: Path,
    units: pd.DataFrame,
    chunksize: int,
    max_chunks: Optional[int],
    fdr_cutoff: float,
    lfc_cutoff: float,
) -> pd.DataFrame:
    stats: dict[str, dict[str, object]] = {}
    deg_path = schema_dir / "08_deg_result.tsv"
    comparison_ids = set(units["comparison_id"])

    for i, chunk in enumerate(iter_deg_chunks(deg_path, comparison_ids, chunksize, max_chunks), start=1):
        update_stats(stats, chunk, fdr_cutoff=fdr_cutoff, lfc_cutoff=lfc_cutoff)
        if i % 10 == 0:
            logging.info("Processed %s nonempty DEG chunks for unit statistics", i)

    rows = []
    for unit_id, row in stats.items():
        out = {k: v for k, v in row.items() if not k.endswith("_set")}
        out["unit_id"] = unit_id
        out["up_down_balance_fdr"] = balance(out["n_up_fdr_0_05"], out["n_down_fdr_0_05"])
        out["up_down_balance_lfc"] = balance(out["n_up_abs_lfc_ge_0_25"], out["n_down_abs_lfc_ge_0_25"])
        out["gene_set"] = ";".join(sorted(row["gene_set"]))
        out["up_gene_set"] = ";".join(sorted(row["up_gene_set"]))
        out["down_gene_set"] = ";".join(sorted(row["down_gene_set"]))
        rows.append(out)

    stats_df = pd.DataFrame(rows)
    if stats_df.empty:
        stats_df = pd.DataFrame(columns=["unit_id", *[k for k in empty_stats() if not k.endswith("_set")]])
    return units.merge(stats_df, on="unit_id", how="left")


def balance(up: object, down: object) -> float:
    up_n = int(up) if pd.notna(up) else 0
    down_n = int(down) if pd.notna(down) else 0
    denom = up_n + down_n
    return float(min(up_n, down_n) / denom) if denom else 0.0


def gene_set_from_row(row: pd.Series, col: str) -> set[str]:
    value = row.get(col, "")
    if not isinstance(value, str) or not value:
        return set()
    return {x for x in value.split(";") if x}


def make_applicability(
    units: pd.DataFrame,
    drug_genes: set[str],
    n_drugs: int,
    target_genes: set[str],
    n_target_drugs: int,
    min_common_genes: int,
    min_gene_set_size: int,
) -> pd.DataFrame:
    rows = []
    has_drug_signatures = bool(drug_genes)
    has_targets = bool(target_genes)

    for _, unit in units.iterrows():
        unit_genes = gene_set_from_row(unit, "gene_set")
        up_genes = gene_set_from_row(unit, "up_gene_set")
        down_genes = gene_set_from_row(unit, "down_gene_set")
        common_drug = unit_genes & drug_genes if has_drug_signatures else set()
        common_target = unit_genes & target_genes if has_targets else set()

        base = {
            "unit_id": unit["unit_id"],
            "source": unit["source"],
            "dataset_id": unit["dataset_id"],
            "disease_id": unit["disease_id"],
            "data_category": unit["data_category"],
            "n_valid_logfc": int_or_zero(unit.get("n_valid_logfc")),
            "n_up": int_or_zero(unit.get("n_up_fdr_0_05")) or int_or_zero(unit.get("n_up_abs_lfc_ge_0_25")),
            "n_down": int_or_zero(unit.get("n_down_fdr_0_05")) or int_or_zero(unit.get("n_down_abs_lfc_ge_0_25")),
        }

        a1_ok = has_drug_signatures and len(common_drug) >= min_common_genes
        a1_reason = ""
        if not has_drug_signatures:
            a1_reason = "missing_drug_signatures"
        elif len(common_drug) < min_common_genes:
            a1_reason = "insufficient_common_genes"
        rows.append(app_row(base, "A1_reverse_correlation", a1_ok,
                            "requires measured drug signatures and enough common genes",
                            a1_reason,
                            len(common_drug), ratio(len(common_drug), len(unit_genes)), n_drugs))

        a2_ok = has_drug_signatures and len(up_genes & drug_genes) >= min_gene_set_size and len(down_genes & drug_genes) >= min_gene_set_size
        a2_reason = ""
        if not has_drug_signatures:
            a2_reason = "missing_drug_signatures"
        elif len(up_genes & drug_genes) < min_gene_set_size or len(down_genes & drug_genes) < min_gene_set_size:
            a2_reason = "insufficient_up_or_down_gene_overlap"
        rows.append(app_row(base, "A2_KS_GSEA_reversal", a2_ok,
                            "requires measured drug ranked signatures and enough up/down overlap",
                            a2_reason, len(common_drug), ratio(len(common_drug), len(unit_genes)), n_drugs))

        a3_ok = has_drug_signatures and int_or_zero(unit.get("n_fdr_available")) > 0 and len(common_drug) >= min_common_genes
        a3_reason = ""
        if not has_drug_signatures:
            a3_reason = "missing_drug_signatures"
        elif int_or_zero(unit.get("n_fdr_available")) == 0:
            a3_reason = "missing_fdr_for_weights"
        elif len(common_drug) < min_common_genes:
            a3_reason = "insufficient_common_genes"
        rows.append(app_row(base, "A3_weighted_RGES_like", a3_ok,
                            "requires disease weights plus measured drug signatures",
                            a3_reason, len(common_drug), ratio(len(common_drug), len(unit_genes)), n_drugs))

        a4_ok = has_targets and len(common_target) >= min_gene_set_size
        rows.append(app_row(base, "A4_network_propagation", a4_ok,
                            "requires drug targets and disease genes; PPI improves propagation",
                            "" if has_targets else "missing_drug_targets",
                            len(common_target), ratio(len(common_target), len(unit_genes)), n_target_drugs))

    return pd.DataFrame(rows)


def int_or_zero(value: object) -> int:
    if pd.isna(value) or value == "":
        return 0
    return int(float(value))


def ratio(num: int, denom: int) -> float:
    return float(num / denom) if denom else 0.0


def app_row(
    base: dict[str, object],
    algorithm: str,
    is_applicable: bool,
    required_input: str,
    failure_reason: str,
    gene_overlap_n: int,
    gene_overlap_ratio: float,
    scoreable_drug_n: int,
    up_overlap_n: Optional[int] = None,
    down_overlap_n: Optional[int] = None,
) -> dict[str, object]:
    return {
        **base,
        "algorithm": algorithm,
        "algorithm_input_dependency": ALGORITHMS[algorithm],
        "is_applicable": bool(is_applicable),
        "failure_reason": failure_reason,
        "required_input": required_input,
        "gene_overlap_n": int(gene_overlap_n),
        "gene_overlap_ratio": gene_overlap_ratio,
        "up_overlap_n": up_overlap_n if up_overlap_n is not None else "",
        "down_overlap_n": down_overlap_n if down_overlap_n is not None else "",
        "scoreable_drug_n": int(scoreable_drug_n),
    }


def write_summary(app: pd.DataFrame, out_dir: Path) -> None:
    summary = (
        app.groupby(["data_category", "algorithm"], as_index=False)
        .agg(
            n_units=("unit_id", "nunique"),
            n_applicable=("is_applicable", "sum"),
            median_gene_overlap=("gene_overlap_n", "median"),
            median_gene_overlap_ratio=("gene_overlap_ratio", "median"),
        )
        .sort_values(["data_category", "algorithm"])
    )
    summary["applicable_ratio"] = summary["n_applicable"] / summary["n_units"].clip(lower=1)
    summary.to_csv(out_dir / "benchmark_applicability_summary.tsv", sep="\t", index=False)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build benchmark data-unit and algorithm-applicability tables.")
    parser.add_argument("--schema_dir", type=Path, default=SCHEMA_DIR)
    parser.add_argument("--out_dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--organism", default="", help="Empty includes all organisms.")
    parser.add_argument("--drug_signatures", type=Path, default=None)
    parser.add_argument("--drug_targets", type=Path, default=None)
    parser.add_argument("--chunksize", type=int, default=500_000)
    parser.add_argument("--max_chunks", type=int, default=None, help="Debug option: scan only first N chunks.")
    parser.add_argument("--fdr_cutoff", type=float, default=0.05)
    parser.add_argument("--lfc_cutoff", type=float, default=0.25)
    parser.add_argument("--min_common_genes", type=int, default=30)
    parser.add_argument("--min_gene_set_size", type=int, default=10)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    setup_logger(args.out_dir)

    organism = args.organism.strip() or None
    logging.info("Building benchmark units from %s", args.schema_dir)
    units = build_unit_metadata(args.schema_dir, organism=organism)
    logging.info("Selected %s completed DEG units", len(units))

    logging.info("Scanning DEG result table for unit QC statistics")
    units = build_unit_stats(
        schema_dir=args.schema_dir,
        units=units,
        chunksize=args.chunksize,
        max_chunks=args.max_chunks,
        fdr_cutoff=args.fdr_cutoff,
        lfc_cutoff=args.lfc_cutoff,
    )

    drug_genes, n_drugs = load_drug_signature_genes(args.drug_signatures)
    target_genes, n_target_drugs = load_target_genes(args.drug_targets)
    logging.info("Drug signature genes: %s; drugs: %s", len(drug_genes), n_drugs)
    logging.info("Drug target genes: %s; target drugs: %s", len(target_genes), n_target_drugs)

    app = make_applicability(
        units=units,
        drug_genes=drug_genes,
        n_drugs=n_drugs,
        target_genes=target_genes,
        n_target_drugs=n_target_drugs,
        min_common_genes=args.min_common_genes,
        min_gene_set_size=args.min_gene_set_size,
    )

    unit_out = units.drop(columns=["gene_set", "up_gene_set", "down_gene_set"], errors="ignore")
    unit_out.to_csv(args.out_dir / "benchmark_units.tsv", sep="\t", index=False)
    app.to_csv(args.out_dir / "benchmark_algorithm_applicability.tsv", sep="\t", index=False)
    write_summary(app, args.out_dir)

    logging.info("Wrote %s", args.out_dir / "benchmark_units.tsv")
    logging.info("Wrote %s", args.out_dir / "benchmark_algorithm_applicability.tsv")
    logging.info("Finished")


if __name__ == "__main__":
    main()
