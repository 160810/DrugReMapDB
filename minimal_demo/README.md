# Minimal frozen-score recalculation example

This small example lets a reviewer recalculate retrieval metrics for the GSE25101 ankylosing-spondylitis comparison using only Python's standard library.

## Files

- `frozen_scores.tsv`: complete finite drug scores for the four workflows in the GSE25101 comparison.
- `reference_positives.tsv`: ChEMBL 36 phase-3-or-higher indication-level reference positives for ankylosing spondylitis.
- `shared_candidates.tsv`: the 577 standardized drug identifiers in the cross-workflow candidate intersection.
- `recalculate.py`: applies descending score order with ascending drug identifier for exact ties, then recalculates native-space and shared-space metrics.
- `expected_metrics.tsv`: frozen reference output for comparison with the regenerated `recomputed_metrics.tsv`.

## Run

From this directory, run:

```text
python recalculate.py
```

The script reports NDCG@50, AP, MRR, Precision@50, Recall@50, candidate and positive counts, precision lift, and the A4 exact-score tie block. The complete frozen score table is used so that ties and ranks can be recalculated consistently.

This example starts from precomputed scores. Consult the [source and version notes](../DATA_SOURCES.md) for the resources used to generate the upstream inputs.

To rerun differential expression from the GEO Series Matrix and regenerate the compact disease signature for this comparison, see [expression/](expression/README.md).
