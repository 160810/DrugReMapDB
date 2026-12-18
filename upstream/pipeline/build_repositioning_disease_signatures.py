#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Build disease signature inputs for the drug repositioning evaluation pipeline.

The repositioning scorer expects one long table where each row is a
comparison-gene differential expression value. This script exports that table
from the integrated database schema, using each completed comparison as one
computable small dataset / disease molecular phenotype unit.

Outputs
=======
    disease_signatures.tsv
        Long table accepted by drug_repositioning_pipeline.py.

    signature_units_manifest.tsv
        One row per comparison unit, with cohort metadata and basic DEG QC.

    signature_export_summary.tsv
        Source-level counts for quick inspection.
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Dict, Iterable, Optional, Sequence

import numpy as np
import pandas as pd


ROOT = (Path(__file__).resolve().parents[2] / 'work')
DEFAULT_SCHEMA_DIR = ROOT / "schema" / "tsv_templates"
DEFAULT_OUT_DIR = ROOT / "pipeline" / "repositioning_inputs"


def setup_logger(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.StreamHandler(),
            logging.FileHandler(out_dir / "build_disease_signatures.log", encoding="utf-8"),
        ],
    )


def split_csv(value: str) -> list[str]:
    return [x.strip() for x in value.split(",") if x.strip()]


def normalize_bool(value: object) -> bool:
    return str(value).strip().upper() in {"TRUE", "T", "YES", "Y", "1"}


def normalize_token(value: object) -> str:
    if pd.isna(value):
        return ""
    text = str(value).strip()
    return " ".join(text.split())


def read_schema_table(schema_dir: Path, name: str) -> pd.DataFrame:
    path = schema_dir / name
    if not path.exists():
        raise FileNotFoundError(f"Missing schema table: {path}")
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def build_comparison_metadata(
    schema_dir: Path,
    sources: Sequence[str],
    organism: Optional[str],
    completed_only: bool,
) -> pd.DataFrame:
    source_df = read_schema_table(schema_dir, "01_source_meta.tsv")
    cohort_df = read_schema_table(schema_dir, "03_cohort_meta.tsv")
    comp_df = read_schema_table(schema_dir, "06_comparison_meta.tsv")

    meta = (
        comp_df.merge(cohort_df, on="cohort_id", how="left", suffixes=("", "_cohort"))
        .merge(source_df, on="source_id", how="left", suffixes=("", "_source"))
    )

    if completed_only and "comparison_status" in meta.columns:
        meta = meta[meta["comparison_status"].str.lower().eq("completed")].copy()

    if "comparison_type" in meta.columns:
        meta = meta[meta["comparison_type"].str.lower().eq("differential_expression")].copy()

    if organism:
        meta = meta[meta["organism"].str.casefold().eq(organism.casefold())].copy()

    if sources:
        source_terms = {s.casefold() for s in sources}
        source_name = meta["source_name"].str.casefold()
        source_type = meta["source_type"].str.casefold()
        meta = meta[source_name.isin(source_terms) | source_type.isin(source_terms)].copy()

    meta = meta[meta["comparison_id"].astype(str).str.len() > 0].copy()

    out = pd.DataFrame(
        {
            "comparison_id": meta["comparison_id"],
            "source": meta["source_type"].where(meta["source_type"].astype(str).str.len() > 0, meta["source_name"]),
            "dataset_id": meta["accession"].where(meta["accession"].astype(str).str.len() > 0, meta["cohort_id"]),
            "disease_id": meta["disease_name"].where(meta["disease_name"].astype(str).str.len() > 0, meta["cohort_name"]),
            "contrast_id": meta["comparison_id"],
            "comparison_name": meta["comparison_name"],
            "cohort_id": meta["cohort_id"],
            "cohort_name": meta["cohort_name"],
            "analysis_level": meta["analysis_level"],
            "group_a_label": meta["group_a_label"],
            "group_b_label": meta["group_b_label"],
            "n_group_a": meta["n_group_a"],
            "n_group_b": meta["n_group_b"],
            "organism": meta["organism"],
            "platform": meta["platform"],
            "data_type": meta["data_type"],
            "included_in_analysis": meta["included_in_analysis"],
            "comparison_note": meta["comparison_note"],
            "cohort_note": meta["cohort_note"],
        }
    )

    out = out[out["included_in_analysis"].map(normalize_bool)].copy()
    for col in out.columns:
        out[col] = out[col].map(normalize_token)

    logging.info("Selected %s comparison units for export", len(out))
    return out.drop_duplicates("comparison_id")


def empty_stats() -> Dict[str, float]:
    return {
        "n_genes": 0,
        "n_valid_logfc": 0,
        "n_fdr_available": 0,
        "n_significant_fdr_0_05": 0,
        "n_up_fdr_0_05": 0,
        "n_down_fdr_0_05": 0,
        "min_fdr": np.nan,
        "max_abs_logfc": np.nan,
    }


def update_stats(stats: dict[str, Dict[str, float]], chunk: pd.DataFrame) -> None:
    if chunk.empty:
        return

    tmp = chunk.copy()
    tmp["abs_logfc"] = tmp["logFC"].abs()
    tmp["fdr_sig"] = tmp["FDR"].le(0.05)
    tmp["up_sig"] = tmp["fdr_sig"] & tmp["logFC"].gt(0)
    tmp["down_sig"] = tmp["fdr_sig"] & tmp["logFC"].lt(0)

    grouped = tmp.groupby("comparison_id", sort=False)
    for comparison_id, g in grouped:
        row = stats.setdefault(str(comparison_id), empty_stats())
        row["n_genes"] += int(len(g))
        row["n_valid_logfc"] += int(g["logFC"].notna().sum())
        row["n_fdr_available"] += int(g["FDR"].notna().sum())
        row["n_significant_fdr_0_05"] += int(g["fdr_sig"].sum())
        row["n_up_fdr_0_05"] += int(g["up_sig"].sum())
        row["n_down_fdr_0_05"] += int(g["down_sig"].sum())

        min_fdr = g["FDR"].min(skipna=True)
        if pd.notna(min_fdr):
            row["min_fdr"] = (
                float(min_fdr)
                if pd.isna(row["min_fdr"])
                else min(float(row["min_fdr"]), float(min_fdr))
            )

        max_abs = g["abs_logfc"].max(skipna=True)
        if pd.notna(max_abs):
            row["max_abs_logfc"] = (
                float(max_abs)
                if pd.isna(row["max_abs_logfc"])
                else max(float(row["max_abs_logfc"]), float(max_abs))
            )


def iter_deg_chunks(path: Path, chunksize: int) -> Iterable[pd.DataFrame]:
    usecols = ["comparison_id", "gene_symbol", "gene_id", "logfc", "p_value", "fdr"]
    for chunk in pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        usecols=usecols,
        keep_default_na=False,
        chunksize=chunksize,
    ):
        yield chunk


def export_disease_signatures(
    schema_dir: Path,
    out_dir: Path,
    comparison_meta: pd.DataFrame,
    chunksize: int,
    min_genes: int,
    max_chunks: Optional[int],
) -> pd.DataFrame:
    deg_path = schema_dir / "08_deg_result.tsv"
    if not deg_path.exists():
        raise FileNotFoundError(f"Missing DEG result table: {deg_path}")

    out_path = out_dir / "disease_signatures.tsv"
    valid_ids = set(comparison_meta["comparison_id"])
    meta_cols = [
        "comparison_id",
        "source",
        "dataset_id",
        "disease_id",
        "contrast_id",
        "analysis_level",
        "group_a_label",
        "group_b_label",
        "n_group_a",
        "n_group_b",
        "organism",
        "platform",
    ]
    meta_lookup = comparison_meta[meta_cols].copy()
    stats: dict[str, Dict[str, float]] = {}

    wrote_header = False
    total_in = 0
    total_out = 0

    for i, chunk in enumerate(iter_deg_chunks(deg_path, chunksize), start=1):
        if max_chunks is not None and i > max_chunks:
            logging.info("Stopping early after %s DEG chunks because --max_chunks was set", max_chunks)
            break

        total_in += len(chunk)
        chunk = chunk[chunk["comparison_id"].isin(valid_ids)].copy()
        if chunk.empty:
            if i % 20 == 0:
                logging.info("Processed %s DEG chunks; exported %s rows", i, total_out)
            continue

        gene = chunk["gene_symbol"].astype(str).str.strip()
        fallback_gene = chunk["gene_id"].astype(str).str.strip()
        chunk["gene"] = gene.where(~gene.str.lower().isin({"", "nan", "none"}), fallback_gene)
        chunk["logFC"] = pd.to_numeric(chunk["logfc"], errors="coerce")
        chunk["pvalue"] = pd.to_numeric(chunk["p_value"], errors="coerce")
        chunk["FDR"] = pd.to_numeric(chunk["fdr"], errors="coerce")
        chunk[["pvalue", "FDR"]] = chunk[["pvalue", "FDR"]].replace([np.inf, -np.inf], np.nan)
        finite_logfc = np.isfinite(chunk["logFC"].to_numpy(dtype=float))
        chunk = chunk[(chunk["gene"].astype(str).str.len() > 0) & finite_logfc].copy()
        if chunk.empty:
            continue

        update_stats(stats, chunk[["comparison_id", "logFC", "FDR"]])

        export = chunk[["comparison_id", "gene", "logFC", "pvalue", "FDR"]].merge(
            meta_lookup, on="comparison_id", how="left"
        )
        export["phenotype"] = export["analysis_level"]
        export = export.rename(columns={"n_group_a": "n_case", "n_group_b": "n_control"})
        export = export[
            [
                "source",
                "dataset_id",
                "disease_id",
                "contrast_id",
                "gene",
                "logFC",
                "pvalue",
                "FDR",
                "organism",
                "phenotype",
                "platform",
                "n_case",
                "n_control",
                "group_a_label",
                "group_b_label",
                "comparison_id",
            ]
        ].copy()

        export.to_csv(
            out_path,
            sep="\t",
            index=False,
            mode="w" if not wrote_header else "a",
            header=not wrote_header,
        )
        wrote_header = True
        total_out += len(export)

        if i % 10 == 0:
            logging.info("Processed %s DEG chunks; exported %s rows", i, total_out)

    logging.info("Scanned %s DEG rows; exported %s disease signature rows", total_in, total_out)

    stats_df = pd.DataFrame.from_dict(stats, orient="index").reset_index(names="comparison_id")
    if stats_df.empty:
        stats_df = pd.DataFrame(columns=["comparison_id", *empty_stats().keys()])

    manifest = comparison_meta.merge(stats_df, on="comparison_id", how="left")
    stat_cols = list(empty_stats().keys())
    for col in stat_cols:
        manifest[col] = pd.to_numeric(manifest[col], errors="coerce")
    count_cols = [c for c in stat_cols if c.startswith("n_")]
    manifest[count_cols] = manifest[count_cols].fillna(0).astype(int)
    manifest["passes_min_genes"] = manifest["n_valid_logfc"].ge(min_genes)
    manifest["signature_id"] = (
        manifest["source"]
        + "|"
        + manifest["dataset_id"]
        + "|"
        + manifest["disease_id"]
        + "|"
        + manifest["contrast_id"]
    )

    manifest.to_csv(out_dir / "signature_units_manifest.tsv", sep="\t", index=False)

    summary = (
        manifest.groupby("source", as_index=False)
        .agg(
            n_units=("comparison_id", "nunique"),
            n_exportable_units=("passes_min_genes", "sum"),
            median_genes=("n_valid_logfc", "median"),
            median_significant_fdr_0_05=("n_significant_fdr_0_05", "median"),
        )
        .sort_values("source")
    )
    summary.to_csv(out_dir / "signature_export_summary.tsv", sep="\t", index=False)
    return manifest


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Export computable disease signature units for drug repositioning."
    )
    parser.add_argument("--schema_dir", type=Path, default=DEFAULT_SCHEMA_DIR)
    parser.add_argument("--out_dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument(
        "--sources",
        default="tcga,geo,arrayexpress,literature",
        help="Comma-separated source_name/source_type filters. Use an empty string for all sources.",
    )
    parser.add_argument("--organism", default="Homo sapiens", help="Set empty string to disable organism filtering.")
    parser.add_argument("--include_incomplete", action="store_true", help="Keep non-completed comparisons.")
    parser.add_argument("--chunksize", type=int, default=500_000)
    parser.add_argument("--min_genes", type=int, default=30)
    parser.add_argument("--max_chunks", type=int, default=None, help="Debug option: scan only the first N DEG chunks.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    setup_logger(args.out_dir)
    sources = split_csv(args.sources)
    organism = args.organism.strip() or None

    logging.info("Building repositioning disease signatures")
    logging.info("Schema dir: %s", args.schema_dir)
    logging.info("Output dir: %s", args.out_dir)
    logging.info("Sources: %s", sources if sources else "all")
    logging.info("Organism: %s", organism if organism else "all")

    comparison_meta = build_comparison_metadata(
        schema_dir=args.schema_dir,
        sources=sources,
        organism=organism,
        completed_only=not args.include_incomplete,
    )
    manifest = export_disease_signatures(
        schema_dir=args.schema_dir,
        out_dir=args.out_dir,
        comparison_meta=comparison_meta,
        chunksize=args.chunksize,
        min_genes=args.min_genes,
        max_chunks=args.max_chunks,
    )

    logging.info("Wrote %s unit rows to signature_units_manifest.tsv", len(manifest))
    logging.info("Finished")


if __name__ == "__main__":
    main()
