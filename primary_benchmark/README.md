# Primary candidate-space benchmark

This example starts from the complete finite native-space drug scores used for the 69 primary-analysis comparison units. The units span 52 cohorts and 46 disease labels. The benchmark evaluates the four workflows in their native candidate spaces and in the shared set of 577 drugs.

| Input | Contents |
| --- | --- |
| `units.tsv` | Primary-analysis rows from [Supplementary Table S5](../tables/Table_S5_unit_inclusion.tsv), with stable unit, dataset, disease and cohort identifiers and the bootstrap cluster ID. |
| `native_scores.tsv.gz` | 633,834 rows with comparison signature ID, workflow, standardized drug ID and finite score. The archived native spaces contain 1,601 drugs for each of A1–A3 and 4,383 for A4 per unit. |
| [Shared candidates](../minimal_demo/shared_candidates.tsv) | The fixed set of 577 standardized drug IDs. |
| [Supplementary Table S2](../tables/Table_S2_reference_relationships.tsv) | ChEMBL 36 reference positives selected by the indication-level phase ≥3 rule. |
| `SHA256SUMS` | Byte-level checksums for the two input files in this directory. |

The native scores were exported from the project score extract used for the manuscript evaluation (`reference_evaluable_complete_scores_v2.pkl`). That extract was created from the complete A1–A4 formal mouse-ortholog run and sorted by descending score, with ascending standardized drug ID for exact ties. The gzip file contains the selected primary-analysis records as UTF-8 TSV.

## Recalculate

From the repository root:

```sh
python -m pip install -r requirements.txt
python primary_benchmark/recalculate.py
```

The script reranks the supplied scores, computes per-unit retrieval metrics and Top-50 overlap, and recalculates the cohort-bootstrap intervals and paired differences. It regenerates 1,000 replicates per workflow for each control: a uniform subset of 577 candidates common to the units within a replicate, and a 577-candidate subset matched to the observed shared-space positive count within each unit. The random seeds, iteration order and aggregation follow the manuscript analysis.

The script validates the results against the archived analysis data and writes them to `outputs/primary_benchmark/`. See the [upstream guide](../upstream/README.md) for score generation.
The script validates the results against the archived analysis data and writes them to `outputs/primary_benchmark/`. See the [upstream guide](../upstream/README.md) for score generation.
