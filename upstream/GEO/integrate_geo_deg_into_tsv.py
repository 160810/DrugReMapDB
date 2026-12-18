from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = (Path(__file__).resolve().parents[2] / 'work')
TSV_PATH = ROOT / "schema" / "tsv_templates" / "08_deg_result.tsv"
COMPARISON_TSV = ROOT / "schema" / "tsv_templates" / "06_comparison_meta.tsv"

HUMAN_RUN_LOG = ROOT / "GEO" / "geo_data" / "Homo_sapians" / "deg_results" / "deg_run_log.tsv"
MOUSE_RUN_LOG = ROOT / "GEO" / "geo_data" / "Mus_musculus" / "deg_results" / "deg_run_log.tsv"

TMP_PATH = TSV_PATH.with_suffix(".tmp.tsv")


def sanitize_token(value: str) -> str:
    text = str(value).strip()
    import re

    text = re.sub(r"\s+", "_", text)
    text = re.sub(r"[^A-Za-z0-9._+=-]+", "_", text)
    return text.strip("_") or "NA"


def build_comparison_id(prefix: str, gse: str, folder_tag: str, comp_raw: str) -> str:
    return f"CMP_GEO_{prefix}_{sanitize_token(gse)}_{sanitize_token(folder_tag)}_{sanitize_token(comp_raw)}"


def existing_geo_comparisons() -> set[str]:
    comp_df = pd.read_csv(COMPARISON_TSV, sep="\t", dtype=str).fillna("")
    return set(comp_df.loc[comp_df["comparison_id"].str.startswith("CMP_GEO_"), "comparison_id"])


def iter_geo_result_rows(run_log_path: Path, prefix: str, folder_col: str):
    run_df = pd.read_csv(run_log_path, sep="\t", dtype=str).fillna("")
    run_df = run_df[run_df["Status"] == "OK"].copy()

    for _, run_row in run_df.iterrows():
        gse = run_row["GSE"]
        folder_tag = run_row[folder_col]
        result_path = Path(run_row["Output"])
        if not result_path.exists():
            continue

        wide = pd.read_csv(result_path, sep="\t")
        if "Probe" not in wide.columns:
            continue
        if "GeneSymbol" not in wide.columns:
            wide["GeneSymbol"] = ""

        logfc_cols = [c for c in wide.columns if c.startswith("log2FC__")]
        for logfc_col in logfc_cols:
            comp_raw = logfc_col.removeprefix("log2FC__")
            p_col = f"P__{comp_raw}"
            fdr_col = f"FDR__{comp_raw}"
            if p_col not in wide.columns or fdr_col not in wide.columns:
                continue

            comparison_id = build_comparison_id(prefix, gse, folder_tag, comp_raw)
            sub = wide[["Probe", "GeneSymbol", logfc_col, p_col, fdr_col]].copy()
            sub.columns = ["Probe", "GeneSymbol", "logfc", "p_value", "fdr"]

            probe_vals = sub["Probe"].astype(str).fillna("")
            gene_vals = sub["GeneSymbol"].astype(str).fillna("").str.strip()
            gene_vals = gene_vals.mask(gene_vals.str.lower().isin({"", "nan", "none"}), probe_vals)

            dup_mask = gene_vals.duplicated(keep=False)
            gene_vals = gene_vals.where(~dup_mask, gene_vals + "|" + probe_vals)

            sub["comparison_id"] = comparison_id
            sub["gene_symbol"] = gene_vals
            sub["gene_id"] = probe_vals
            sub["direction"] = sub["logfc"].apply(
                lambda x: "up" if pd.notna(x) and x > 0 else ("down" if pd.notna(x) and x < 0 else "flat")
            )
            sub["significant_flag"] = (
                pd.to_numeric(sub["fdr"], errors="coerce").lt(0.05) & pd.to_numeric(sub["logfc"], errors="coerce").notna()
            ).map({True: "TRUE", False: "FALSE"})
            sub["rank_score"] = (
                pd.to_numeric(sub["logfc"], errors="coerce").abs()
                * (-np.log10(pd.to_numeric(sub["fdr"], errors="coerce").clip(lower=1e-300)))
            )
            sub["statistic"] = ""
            sub["avg_expression"] = ""

            out = sub[
                [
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
            ].copy()
            out = out.fillna("")
            for row in out.itertuples(index=False, name=None):
                yield row


def main() -> None:
    geo_comp_ids = existing_geo_comparisons()
    written_geo_rows = 0
    kept_rows = 0

    with TSV_PATH.open("r", encoding="utf-8", newline="") as src, TMP_PATH.open(
        "w", encoding="utf-8", newline=""
    ) as dst:
        reader = csv.reader(src, delimiter="\t")
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")

        header = next(reader)
        writer.writerow(header)

        for row in reader:
            if row and row[0].startswith("CMP_GEO_"):
                continue
            writer.writerow(row)
            kept_rows += 1

        for row in iter_geo_result_rows(HUMAN_RUN_LOG, "HS", "ClassFolder"):
            if row[0] in geo_comp_ids:
                writer.writerow(row)
                written_geo_rows += 1

        for row in iter_geo_result_rows(MOUSE_RUN_LOG, "MM", "CategoryFolder"):
            if row[0] in geo_comp_ids:
                writer.writerow(row)
                written_geo_rows += 1

    TMP_PATH.replace(TSV_PATH)
    print(f"Kept non-GEO rows: {kept_rows}")
    print(f"Written GEO DEG rows: {written_geo_rows}")
    print(f"Updated: {TSV_PATH}")


if __name__ == "__main__":
    main()
