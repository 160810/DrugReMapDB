#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Convert LINCS GSE70138 Level5 GCTX into aggregated drug signatures."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


ROOT = (Path(__file__).resolve().parents[2] / 'work')
SUPP = ROOT / "pipeline" / "supplementary_data"
PREP = ROOT / "pipeline" / "prepared_inputs"
DEFAULT_GCTX = PREP / "lincs_gse70138" / "GSE70138_Broad_LINCS_Level5_COMPZ_n118050x12328_2017-03-06.gctx"


def setup_logger(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.StreamHandler(),
            logging.FileHandler(out_dir / "prepare_lincs_drug_signatures.log", encoding="utf-8"),
        ],
    )


def decode_array(values) -> list[str]:
    return [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in values]


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare LINCS drug_signatures.tsv.gz.")
    parser.add_argument("--gctx", type=Path, default=DEFAULT_GCTX)
    parser.add_argument("--gene_info", type=Path, default=SUPP / "GSE70138_Broad_LINCS_gene_info_2017-03-06.txt.gz")
    parser.add_argument("--sig_info", type=Path, default=SUPP / "GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz")
    parser.add_argument("--pert_info", type=Path, default=SUPP / "GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz")
    parser.add_argument("--chembl_structures", type=Path, default=PREP / "compound_structures_chembl.tsv")
    parser.add_argument("--out", type=Path, default=PREP / "drug_signatures_lincs_gse70138.tsv.gz")
    parser.add_argument("--mapped_only", action="store_true", default=True)
    parser.add_argument("--gene_chunk_size", type=int, default=128)
    args = parser.parse_args()

    setup_logger(args.out.parent)
    logging.info("Loading metadata")
    sig_info = pd.read_csv(args.sig_info, sep="\t", compression="gzip", dtype=str)
    pert_info = pd.read_csv(args.pert_info, sep="\t", compression="gzip", dtype=str)
    gene_info = pd.read_csv(args.gene_info, sep="\t", compression="gzip", dtype=str)
    chembl = pd.read_csv(args.chembl_structures, sep="\t", dtype=str, usecols=["drug_id", "inchi_key"])
    chembl = chembl.dropna(subset=["inchi_key"]).drop_duplicates("inchi_key")

    pert_map = pert_info.merge(chembl, on="inchi_key", how="left")
    if args.mapped_only:
        pert_map = pert_map[pert_map["drug_id"].notna()].copy()
    else:
        pert_map["drug_id"] = pert_map["drug_id"].fillna(pert_map["pert_id"])

    sig = sig_info[sig_info["pert_type"].eq("trt_cp")].merge(
        pert_map[["pert_id", "drug_id", "pert_iname"]],
        on="pert_id",
        how="inner",
        suffixes=("", "_pert"),
    )
    if "pert_iname_pert" in sig.columns:
        sig["drug_name"] = sig["pert_iname_pert"].fillna(sig.get("pert_iname", ""))
    else:
        sig["drug_name"] = sig.get("pert_iname", "")
    sig = sig[sig["drug_id"].notna()].copy()

    with h5py.File(args.gctx, "r") as h5:
        matrix = h5["0/DATA/0/matrix"]
        sig_ids = decode_array(h5["0/META/COL/id"][:])
        row_gene_ids = decode_array(h5["0/META/ROW/id"][:])

        sig_index = pd.Series(np.arange(len(sig_ids)), index=sig_ids, name="matrix_idx")
        sig = sig.merge(sig_index, left_on="sig_id", right_index=True, how="inner")
        sig = sig.sort_values("matrix_idx").reset_index(drop=True)
        selected_idx = sig["matrix_idx"].to_numpy(dtype=np.int64)
        selected_drugs = sig["drug_id"].to_numpy()

        gene_lookup = gene_info[["pr_gene_id", "pr_gene_symbol"]].copy()
        gene_lookup["pr_gene_id"] = gene_lookup["pr_gene_id"].astype(str)
        gene_symbol = pd.Series(gene_lookup["pr_gene_symbol"].values, index=gene_lookup["pr_gene_id"]).to_dict()
        genes = [str(gene_symbol.get(gid, gid)).upper() for gid in row_gene_ids]

        unique_drugs = pd.Index(sorted(pd.unique(selected_drugs)))
        logging.info("Selected %s signatures, %s mapped drugs, %s genes", len(sig), len(unique_drugs), len(genes))

        sig[["sig_id", "pert_id", "drug_id", "drug_name", "cell_id", "pert_idose", "pert_itime"]].to_csv(
            args.out.parent / "drug_signatures_lincs_gse70138_signature_manifest.tsv",
            sep="\t",
            index=False,
        )

        mode = "wt"
        header = True
        for start in range(0, len(genes), args.gene_chunk_size):
            end = min(start + args.gene_chunk_size, len(genes))
            logging.info("Processing gene chunk %s:%s", start, end)
            block = matrix[selected_idx, start:end]
            df = pd.DataFrame(block, columns=genes[start:end])
            df.insert(0, "drug_id", selected_drugs)
            med = df.groupby("drug_id", sort=True).median(numeric_only=True)
            long = med.reset_index().melt(id_vars="drug_id", var_name="gene", value_name="logFC")
            long = long.merge(
                sig[["drug_id", "drug_name"]].drop_duplicates("drug_id"),
                on="drug_id",
                how="left",
            )
            long = long[["drug_id", "drug_name", "gene", "logFC"]]
            long.to_csv(args.out, sep="\t", index=False, mode=mode, header=header, compression="gzip")
            mode = "at"
            header = False

    summary = pd.DataFrame(
        [{
            "n_input_signatures": len(sig),
            "n_drugs": len(unique_drugs),
            "n_genes": len(genes),
            "n_output_rows": len(unique_drugs) * len(genes),
            "output": str(args.out),
        }]
    )
    summary.to_csv(args.out.parent / "drug_signatures_lincs_gse70138_summary.tsv", sep="\t", index=False)
    logging.info("Finished: %s", args.out)


if __name__ == "__main__":
    main()
