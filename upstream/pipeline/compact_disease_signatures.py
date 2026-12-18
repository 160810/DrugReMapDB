#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Create a memory-friendly disease signature table for full benchmark scoring."""

from __future__ import annotations

import argparse
import heapq
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = (Path(__file__).resolve().parents[2] / 'work')
DEFAULT_INPUT = ROOT / "pipeline" / "repositioning_inputs_full" / "disease_signatures.tsv"
DEFAULT_OUTPUT = ROOT / "pipeline" / "repositioning_inputs_full" / "disease_signatures_compact.tsv"


META_COLS = [
    "source",
    "dataset_id",
    "disease_id",
    "contrast_id",
    "organism",
    "phenotype",
    "platform",
    "n_case",
    "n_control",
    "comparison_id",
]


def score_rows(chunk: pd.DataFrame) -> pd.DataFrame:
    chunk = chunk.copy()
    chunk["logFC"] = pd.to_numeric(chunk["logFC"], errors="coerce")
    chunk["FDR"] = pd.to_numeric(chunk.get("FDR"), errors="coerce")
    chunk["pvalue"] = pd.to_numeric(chunk.get("pvalue"), errors="coerce")
    chunk = chunk[np.isfinite(chunk["logFC"].to_numpy(dtype=float))].copy()
    q = chunk["FDR"].fillna(1.0).clip(lower=1e-300)
    chunk["_rank_score"] = chunk["logFC"].abs() * (-np.log10(q))
    chunk["_rank_score"] = chunk["_rank_score"].where(np.isfinite(chunk["_rank_score"]), chunk["logFC"].abs())
    chunk["_direction"] = np.where(chunk["logFC"].ge(0), "up", "down")
    chunk["_signature_id"] = (
        chunk["source"].astype(str)
        + "|"
        + chunk["dataset_id"].astype(str)
        + "|"
        + chunk["disease_id"].astype(str)
        + "|"
        + chunk["contrast_id"].astype(str)
    )
    return chunk


def main() -> None:
    parser = argparse.ArgumentParser(description="Compact disease signatures to top up/down genes.")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--top_per_direction", type=int, default=500)
    parser.add_argument("--chunksize", type=int, default=500_000)
    args = parser.parse_args()

    heaps: dict[tuple[str, str], list[tuple[float, int, dict]]] = {}
    counter = 0
    total = 0

    for i, chunk in enumerate(pd.read_csv(args.input, sep="\t", chunksize=args.chunksize), start=1):
        total += len(chunk)
        chunk = score_rows(chunk)
        cols = META_COLS + ["gene", "logFC", "pvalue", "FDR", "_rank_score", "_direction", "_signature_id"]
        for data in chunk[cols].to_dict(orient="records"):
            sig = data.pop("_signature_id")
            direction = data.pop("_direction")
            rank = float(data.pop("_rank_score"))
            key = (sig, direction)
            heap = heaps.setdefault(key, [])
            counter += 1
            item = (rank, counter, data)
            if len(heap) < args.top_per_direction:
                heapq.heappush(heap, item)
            elif rank > heap[0][0]:
                heapq.heapreplace(heap, item)
        if i % 10 == 0:
            kept = sum(len(v) for v in heaps.values())
            print(f"Processed chunks={i}, input_rows={total}, kept_rows={kept}")

    rows = []
    for heap in heaps.values():
        rows.extend(item[2] for item in heap)
    out = pd.DataFrame(rows)
    out = out[META_COLS + ["gene", "logFC", "pvalue", "FDR"]]
    out = out.sort_values(["source", "dataset_id", "disease_id", "contrast_id", "gene"])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, sep="\t", index=False)

    summary = pd.DataFrame([{
        "input": str(args.input),
        "output": str(args.output),
        "input_rows": total,
        "output_rows": len(out),
        "top_per_direction": args.top_per_direction,
        "n_signatures": out[["source", "dataset_id", "disease_id", "contrast_id"]].drop_duplicates().shape[0],
    }])
    summary.to_csv(args.output.with_name(args.output.stem + "_summary.tsv"), sep="\t", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
