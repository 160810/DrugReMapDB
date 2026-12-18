# DrugReMapDB

**A quality-aware protocol for evaluating transcriptomic signature readiness and candidate-space effects in drug-repositioning workflows**

[DrugReMapDB website](http://cnitbiotool.net/DrugReMapDB/) · [Data sources and attribution](DATA_SOURCES.md) · [Upstream processing](upstream/README.md)

This repository contains research inputs, algorithms and numerical checks for comparisons from GEO, ArrayExpress and TCGA-Xena. Each unit represents one contrast with a specified direction. Catalog screening, observed scores and eligibility for reference-based evaluation are tracked separately.

## Reproduce the analyses

Run these commands from the repository root in a clean environment with Python 3.12.8. After installing the dependencies, the checks run offline.

```sh
python -m pip install -r requirements.txt
python run_checks.py
```

The runner verifies the distributed files against `SHA256SUMS`, then runs the checks below. Results go to `outputs/` and `minimal_demo/recomputed_metrics.tsv`. Repeated runs replace these generated outputs. To develop modified code, run the individual scripts directly or keep an intact copy for checksum verification.

| Directory | What can be verified |
| --- | --- |
| [minimal_demo](minimal_demo/README.md) | Run `python minimal_demo/recalculate.py` with the standard library to recalculate GSE25101 retrieval metrics from complete scores. The [expression example](minimal_demo/expression/README.md) also supports rebuilding this signature with R and two public GEO files. |
| [signatures](signatures/) | Three compressed TSV files contain 1,888,177 compact records for 1,896 units. After identifier processing and duplicate collapse there are 1,831,269 gene records. The audit verifies the original combined file checksum, selection counts, fallback and overlap with the 12,328 LINCS genes. |
| [quality_assessment](quality_assessment/) | Recalculate component scores, quality categories, threshold sensitivity, noise proxies and 24 technical endpoint AUROCs. Unit-level inputs come from S7. Technical endpoints share inputs with the assessment rules. |
| [applicability](applicability/) | Rebuild catalog screening with external inputs. The offline audit checks the archived 7,676 unit–workflow records against S7 and verifies observed output counts separately. |
| [scoring](scoring/) | A1 Spearman reversal, A2 KS/GSEA rank-enrichment reversal, A3 FDR-weighted cosine reversal and A4 network propagation. Seven synthetic cases test numerical agreement against independent calculations. |
| [primary_benchmark](primary_benchmark/README.md) | Recompute the matched native and shared candidate analysis from complete scores. Verify the 577-drug intersection per unit, 552 metric rows, paired effects, 2,000 cohort-bootstrap samples and 8,000 random-subset replicate rows. |
| [robustness](robustness/) | Compare 44 archived default run pairs and 132 perturbation comparisons across 11 units. The three input perturbations affect A2–A4, giving 99 affected pairs. Check selected genes, cutoff ties and ranking overlap. |
| [upstream](upstream/README.md) | Source-specific ingestion and differential analysis, mouse ortholog mapping, reference preparation and optional fresh scoring. These steps require additional resources. |

## Analysis scope

The catalog includes 706 datasets and 1,919 comparison units. Of these, 1,824 pass the common catalog screen, 1,896 have scores for at least one workflow and 1,580 have scores for all four. The primary matched analysis covers 69 eligible human comparison units from 52 cohorts and 46 disease labels. [S5](tables/Table_S5_unit_inclusion.tsv) records inclusion decisions, [S5b](tables/Table_S5b_catalog_species_provenance.tsv) records species provenance and [S7](tables/Table_S7_technical_readiness.tsv) covers the full catalog.

The primary ChEMBL 36 reference uses indication-level phase ≥3. The phase 4 sensitivity reference is supplied separately. Ranking ties are broken by ascending standardized drug identifier. Predictions are exploratory measures of retrieval and ranking stability.

## Data organization

- `data/` contains archived numeric evidence, model outputs and comparison-level audit records. Prefixes such as F2 identify corresponding analyses. Historical paths in `source_manifest.tsv` record provenance. Scripts use relative paths inside this repository.
- `tables/` contains 22 machine-readable TSV files aligned to the three main tables and 19 supplementary tables, including S2b and S5b. Several files serve directly as analysis inputs or validation targets.
- `signatures/resource_checksums.tsv` identifies the original compact input and the three prepared external scoring resources. The LINCS gene list supports overlap checks. Fresh scoring also needs drug effect values, drug targets and interaction edges.
- `robustness/official.tsv.gz` and `rerun.tsv.gz` preserve complete score lists for paired comparisons. The other four archives correspond to `parameter_settings.json`. Each archive stores comparison, workflow, drug and score fields.
- `work/` is reserved for optional external resources. Upstream scripts may rewrite their working files. Use separate copies of source data.

The offline checks begin at the documented archived inputs. Full reconstruction of all original expression studies requires additional study files and processing metadata. See [source-specific limitations](tables/Table_S1_upstream_methods.tsv) and [resource attribution](DATA_SOURCES.md).
