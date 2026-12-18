#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Convert BioGRID tab3 zip into a simple human PPI edge list."""

from __future__ import annotations

import argparse
import csv
import logging
import zipfile
from pathlib import Path

import pandas as pd


ROOT = (Path(__file__).resolve().parents[2] / 'work')
DEFAULT_INPUT = ROOT / "pipeline" / "supplementary_data" / "BIOGRID-ALL-5.0.257.tab3.zip"
DEFAULT_OUT = ROOT / "pipeline" / "prepared_inputs" / "ppi_edges_biogrid.tsv"


def setup_logger(out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.StreamHandler(),
            logging.FileHandler(out_path.parent / "prepare_biogrid_ppi.log", encoding="utf-8"),
        ],
    )


def normalize_gene(value: object) -> str:
    text = "" if value is None else str(value).strip().upper()
    return "" if text in {"", "-", "N/A", "NA"} else text


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare BioGRID human-human PPI edges.")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--physical_only", action="store_true", default=True)
    args = parser.parse_args()

    setup_logger(args.out)
    logging.info("Reading %s", args.input)

    edge_counts: dict[tuple[str, str], int] = {}
    evidence: dict[tuple[str, str], set[str]] = {}
    total = human = kept = 0

    with zipfile.ZipFile(args.input) as zf:
        names = zf.namelist()
        if len(names) != 1:
            logging.warning("Zip has %s members; using first tab file", len(names))
        member = [n for n in names if n.lower().endswith(".txt")][0]
        with zf.open(member) as fh:
            wrapper = (line.decode("utf-8", errors="replace") for line in fh)
            reader = csv.DictReader(wrapper, delimiter="\t")
            if reader.fieldnames and reader.fieldnames[0].startswith("#"):
                reader.fieldnames[0] = reader.fieldnames[0].lstrip("#")

            for row in reader:
                total += 1
                if row.get("Organism ID Interactor A") != "9606" or row.get("Organism ID Interactor B") != "9606":
                    continue
                human += 1
                if args.physical_only and row.get("Experimental System Type", "").casefold() != "physical":
                    continue
                a = normalize_gene(row.get("Official Symbol Interactor A"))
                b = normalize_gene(row.get("Official Symbol Interactor B"))
                if not a or not b or a == b:
                    continue
                edge = tuple(sorted((a, b)))
                edge_counts[edge] = edge_counts.get(edge, 0) + 1
                evidence.setdefault(edge, set()).add(row.get("Experimental System", ""))
                kept += 1

    rows = [
        {
            "gene_a": a,
            "gene_b": b,
            "weight": count,
            "source": "BioGRID",
            "evidence_count": count,
            "experimental_systems": ";".join(sorted(x for x in evidence[(a, b)] if x)),
        }
        for (a, b), count in edge_counts.items()
    ]
    out = pd.DataFrame(rows).sort_values(["gene_a", "gene_b"])
    out.to_csv(args.out, sep="\t", index=False)
    logging.info("Total rows: %s; human-human: %s; kept evidence rows: %s", total, human, kept)
    logging.info("Wrote %s unique edges to %s", len(out), args.out)


if __name__ == "__main__":
    main()
