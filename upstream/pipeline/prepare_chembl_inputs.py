#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Extract drug-target and LINCS identifier mapping inputs from ChEMBL SQLite."""

from __future__ import annotations

import argparse
import logging
import sqlite3
from pathlib import Path

import pandas as pd


ROOT = (Path(__file__).resolve().parents[2] / 'work')
DEFAULT_DB = ROOT / "pipeline" / "prepared_inputs" / "chembl_36_sqlite" / "chembl_36.db"
DEFAULT_OUT_DIR = ROOT / "pipeline" / "prepared_inputs"


def setup_logger(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.StreamHandler(),
            logging.FileHandler(out_dir / "prepare_chembl_inputs.log", encoding="utf-8"),
        ],
    )


def normalize_gene(value: object) -> str:
    return str(value).strip().upper()


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare ChEMBL drug targets and InChIKey mappings.")
    parser.add_argument("--db", type=Path, default=DEFAULT_DB)
    parser.add_argument("--out_dir", type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args()
    setup_logger(args.out_dir)

    if not args.db.exists():
        raise FileNotFoundError(args.db)

    con = sqlite3.connect(args.db)

    target_sql = """
    SELECT DISTINCT
        md.chembl_id AS drug_id,
        md.pref_name AS drug_name,
        csyn.component_synonym AS gene,
        td.pref_name AS target_name,
        td.target_type AS target_type,
        dm.action_type AS action_type,
        dm.mechanism_of_action AS mechanism_of_action,
        dm.direct_interaction AS direct_interaction,
        dm.molecular_mechanism AS molecular_mechanism,
        'ChEMBL_drug_mechanism' AS evidence
    FROM drug_mechanism dm
    JOIN molecule_dictionary md ON dm.molregno = md.molregno
    JOIN target_dictionary td ON dm.tid = td.tid
    JOIN target_components tc ON td.tid = tc.tid
    JOIN component_sequences cs ON tc.component_id = cs.component_id
    JOIN component_synonyms csyn ON tc.component_id = csyn.component_id
    WHERE td.tax_id = 9606
      AND cs.tax_id = 9606
      AND csyn.syn_type = 'GENE_SYMBOL'
      AND md.chembl_id IS NOT NULL
      AND csyn.component_synonym IS NOT NULL
    """
    logging.info("Querying ChEMBL drug targets")
    targets = pd.read_sql_query(target_sql, con)
    targets["gene"] = targets["gene"].map(normalize_gene)
    targets = targets[(targets["drug_id"].notna()) & (targets["gene"] != "")].drop_duplicates()
    targets = targets.sort_values(["drug_id", "gene", "target_name"])
    target_out = args.out_dir / "drug_targets_chembl.tsv"
    targets.to_csv(target_out, sep="\t", index=False)

    simple_targets = targets[["drug_id", "gene", "drug_name", "target_type", "evidence"]].drop_duplicates()
    simple_out = args.out_dir / "drug_targets.tsv"
    simple_targets.to_csv(simple_out, sep="\t", index=False)
    logging.info("Wrote %s target rows to %s", len(simple_targets), simple_out)

    struct_sql = """
    SELECT DISTINCT
        md.chembl_id AS drug_id,
        md.pref_name AS drug_name,
        cs.canonical_smiles AS smiles,
        cs.standard_inchi_key AS inchi_key,
        md.max_phase,
        md.therapeutic_flag,
        md.molecule_type
    FROM molecule_dictionary md
    JOIN compound_structures cs ON md.molregno = cs.molregno
    WHERE md.chembl_id IS NOT NULL
      AND cs.canonical_smiles IS NOT NULL
    """
    logging.info("Querying ChEMBL compound structures")
    structures = pd.read_sql_query(struct_sql, con)
    structures = structures.drop_duplicates("drug_id").sort_values("drug_id")
    struct_out = args.out_dir / "compound_structures_chembl.tsv"
    structures.to_csv(struct_out, sep="\t", index=False)

    struct_sql = """
    SELECT DISTINCT
        md.chembl_id AS drug_id,
        md.pref_name AS drug_name,
        cs.canonical_smiles AS smiles,
        cs.standard_inchi_key AS inchi_key,
        md.max_phase,
        md.therapeutic_flag,
        md.molecule_type
    FROM molecule_dictionary md
    JOIN compound_structures cs ON md.molregno = cs.molregno
    WHERE md.chembl_id IS NOT NULL
      AND cs.canonical_smiles IS NOT NULL
    """
    logging.info("Querying ChEMBL compound structures")
    structures = pd.read_sql_query(struct_sql, con)
    structures = structures.drop_duplicates("drug_id").sort_values("drug_id")
    struct_out = args.out_dir / "compound_structures_chembl.tsv"
    structures.to_csv(struct_out, sep="\t", index=False)

    con.close()


if __name__ == "__main__":
    main()
