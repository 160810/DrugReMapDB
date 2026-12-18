#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Map mouse disease-signature genes to strict one-to-one human orthologs.

The downstream drug signatures, drug targets, and PPI files are human-gene based.
For mouse disease signatures, this script uses the MGI mouse-human homology report
and keeps only homology classes that contain exactly one mouse symbol and exactly
one human symbol. Mouse rows without a strict mapping are dropped instead of being
matched by upper-case symbol alone.
"""

from __future__ import annotations

import argparse
import shutil
from collections import Counter
from pathlib import Path

import pandas as pd


ROOT = (Path(__file__).resolve().parents[2] / 'work')
DEFAULT_INPUT_DIR = ROOT / "pipeline" / "repositioning_inputs_all_organisms"
DEFAULT_INPUT = DEFAULT_INPUT_DIR / "disease_signatures.tsv"
DEFAULT_MANIFEST = DEFAULT_INPUT_DIR / "signature_units_manifest.tsv"
DEFAULT_MAPPING = ROOT / "pipeline" / "ortholog_mapping" / "HOM_MouseHumanSequence.rpt"
DEFAULT_OUTPUT_DIR = ROOT / "pipeline" / "repositioning_inputs_mouse_ortholog"
DEFAULT_OUTPUT = DEFAULT_OUTPUT_DIR / "disease_signatures.tsv"


def clean_symbol(value: object) -> str:
    if pd.isna(value):
        return ""
    symbol = str(value).strip()
    if "|" in symbol:
        symbol = symbol.split("|", 1)[0].strip()
    return symbol.upper()


def is_mouse_organism(series: pd.Series) -> pd.Series:
    text = series.fillna("").astype(str).str.lower()
    return text.str.contains("mus musculus", regex=False) | text.str.contains("mouse", regex=False)


def build_strict_mouse_to_human_map(mapping_path: Path, output_dir: Path) -> dict[str, str]:
    mgi = pd.read_csv(mapping_path, sep="\t", dtype=str).fillna("")
    required = {"DB Class Key", "Common Organism Name", "NCBI Taxon ID", "Symbol"}
    missing = required.difference(mgi.columns)
    if missing:
        raise ValueError(f"MGI mapping file is missing columns: {sorted(missing)}")

    mouse_to_human: dict[str, str] = {}
    qc_rows = []
    ambiguous = 0
    strict = 0

    for class_key, group in mgi.groupby("DB Class Key", sort=False):
        taxon = group["NCBI Taxon ID"].astype(str)
        organism = group["Common Organism Name"].astype(str).str.lower()
        mouse_symbols = sorted({
            clean_symbol(s)
            for s in group.loc[(taxon == "10090") | organism.str.contains("mouse", regex=False), "Symbol"]
            if clean_symbol(s)
        })
        human_symbols = sorted({
            clean_symbol(s)
            for s in group.loc[(taxon == "9606") | organism.str.contains("human", regex=False), "Symbol"]
            if clean_symbol(s)
        })
        if len(mouse_symbols) == 1 and len(human_symbols) == 1:
            mouse_to_human[mouse_symbols[0]] = human_symbols[0]
            strict += 1
            status = "strict_1_to_1"
        else:
            ambiguous += 1
            status = "not_1_to_1"
        qc_rows.append({
            "db_class_key": class_key,
            "mouse_symbols": ";".join(mouse_symbols),
            "human_symbols": ";".join(human_symbols),
            "n_mouse_symbols": len(mouse_symbols),
            "n_human_symbols": len(human_symbols),
            "status": status,
        })

    qc = pd.DataFrame(qc_rows)
    qc.to_csv(output_dir / "mgi_mouse_human_ortholog_class_qc.tsv", sep="\t", index=False)
    pd.DataFrame([{
        "mapping_file": str(mapping_path),
        "homology_classes": len(qc),
        "strict_1_to_1_classes": strict,
        "non_1_to_1_classes": ambiguous,
        "mouse_symbols_mapped": len(mouse_to_human),
    }]).to_csv(output_dir / "mgi_mouse_human_ortholog_summary.tsv", sep="\t", index=False)
    return mouse_to_human


def map_signature_table(
    input_path: Path,
    output_path: Path,
    mapping: dict[str, str],
    chunksize: int,
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)

    total_rows = 0
    output_rows = 0
    mouse_rows = 0
    mapped_mouse_rows = 0
    dropped_mouse_rows = 0
    non_mouse_rows = 0
    chunk_count = 0
    unmapped_counter: Counter[str] = Counter()
    mapped_symbol_counter: Counter[str] = Counter()

    first = True
    for chunk in pd.read_csv(input_path, sep="\t", chunksize=chunksize, dtype=str):
        chunk_count += 1
        total_rows += len(chunk)
        mouse_mask = is_mouse_organism(chunk["organism"])
        mouse_chunk = chunk.loc[mouse_mask].copy()
        non_mouse_chunk = chunk.loc[~mouse_mask].copy()

        non_mouse_rows += len(non_mouse_chunk)
        mouse_rows += len(mouse_chunk)

        if not mouse_chunk.empty:
            mouse_keys = mouse_chunk["gene"].map(clean_symbol)
            mapped_genes = mouse_keys.map(mapping)
            mapped_mask = mapped_genes.notna() & mapped_genes.ne("")

            dropped = mouse_keys.loc[~mapped_mask]
            unmapped_counter.update(g for g in dropped if g)

            mapped_mouse = mouse_chunk.loc[mapped_mask].copy()
            mapped_mouse["gene"] = mapped_genes.loc[mapped_mask].to_numpy()
            mapped_symbol_counter.update(mapped_mouse["gene"].astype(str))

            mapped_mouse_rows += len(mapped_mouse)
            dropped_mouse_rows += len(mouse_chunk) - len(mapped_mouse)
            out_chunk = pd.concat([non_mouse_chunk, mapped_mouse], ignore_index=True)
        else:
            out_chunk = non_mouse_chunk

        output_rows += len(out_chunk)
        out_chunk.to_csv(output_path, sep="\t", index=False, mode="w" if first else "a", header=first)
        first = False

        if chunk_count % 10 == 0:
            print(
                f"chunks={chunk_count} input_rows={total_rows} output_rows={output_rows} "
                f"mouse_rows={mouse_rows} mapped_mouse_rows={mapped_mouse_rows} "
                f"dropped_mouse_rows={dropped_mouse_rows}"
            )

    summary = pd.DataFrame([{
        "input": str(input_path),
        "output": str(output_path),
        "input_rows": total_rows,
        "output_rows": output_rows,
        "non_mouse_rows_kept": non_mouse_rows,
        "mouse_rows": mouse_rows,
        "mouse_rows_mapped_kept": mapped_mouse_rows,
        "mouse_rows_unmapped_dropped": dropped_mouse_rows,
        "unique_unmapped_mouse_symbols": len(unmapped_counter),
        "unique_mapped_human_symbols": len(mapped_symbol_counter),
    }])
    summary.to_csv(output_path.with_name("mouse_ortholog_signature_mapping_summary.tsv"), sep="\t", index=False)

    pd.DataFrame(
        [{"mouse_symbol": gene, "rows_dropped": count} for gene, count in unmapped_counter.most_common()]
    ).to_csv(output_path.with_name("mouse_ortholog_unmapped_gene_counts.tsv"), sep="\t", index=False)

    pd.DataFrame(
        [{"human_symbol": gene, "mapped_rows": count} for gene, count in mapped_symbol_counter.most_common()]
    ).to_csv(output_path.with_name("mouse_ortholog_mapped_human_gene_counts.tsv"), sep="\t", index=False)

    print(summary.to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser(description="Create mouse-to-human ortholog mapped disease signatures.")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--mapping", type=Path, default=DEFAULT_MAPPING)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--chunksize", type=int, default=500_000)
    args = parser.parse_args()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    mapping = build_strict_mouse_to_human_map(args.mapping, args.output.parent)
    map_signature_table(args.input, args.output, mapping, args.chunksize)

    if args.manifest.exists():
        shutil.copy2(args.manifest, args.output.parent / "signature_units_manifest.source_all_organisms.tsv")


if __name__ == "__main__":
    main()
