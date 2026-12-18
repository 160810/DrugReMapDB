# Upstream data processing and optional scoring

Run commands from the repository root. The offline benchmark can be reproduced directly with the packaged scores. The workflows below require downloaded resources or a working copy of the study metadata. Use a separate `work/` directory. Schema import and synchronization scripts update working tables in place.

```sh
python -m pip install -r upstream/requirements.txt
```

For source processing, use R with limma and readxl. The GSE25101 example requires limma only. Resource versions and study-specific constraints are described in [S1](../tables/Table_S1_upstream_methods.tsv) and [DATA_SOURCES.md](../DATA_SOURCES.md).

## Expression sources

| Source | Entry points and required inputs |
| --- | --- |
| GEO | Start with the [GSE25101 example](../minimal_demo/expression/README.md). For larger batches, run `Rscript upstream/GEO/run_geo_deg_limma.R --mode=human` or use `--mode=mouse`. The original layout uses `work/GEO/geo_data/{Homo_sapians,Mus_musculus}/` with `class/` and `expression/` subdirectories and a shared `GPL_Annotation/`. The historical directory spelling is intentional. Mouse grouping can also require the study workbook. |
| ArrayExpress | Under `work/arrayexpress/`, supply SDRF files in `sdrf/sdrf_mtab/` and processed matrices in `deg_work/downloads/`. The scripts cover SDRF filtering, strict comparison selection, readiness, expression and group preparation, Welch tests, result aggregation and schema import. Batch preparation depends on the study grouping manifests. |
| TCGA-Xena | Supply `work/tcga_raw/Hiseq/`, `work/tcga_raw/phenotype/`, the processed project directories containing contrast files such as `BLCA/FC_result_BLCA.csv`, and `work/tcga_life/` for survival results. The scripts import and synchronize archived estimates. Some historical models and adjustment universes are incompletely documented. |

The original working schema, full matrices and curated batch assignments are external inputs. Reuse `signatures/*.tsv.gz` to start from the archived scoring inputs. The sample-level walkthrough covers GSE25101.

## Signature preparation from the study schema

With populated metadata and differential-expression tables under `work/schema/tsv_templates/` and the MGI report in `work/pipeline/ortholog_mapping/HOM_MouseHumanSequence.rpt`, the three processing stages are as follows.

```sh
python upstream/pipeline/build_repositioning_disease_signatures.py --sources tcga,geo,arrayexpress --organism= --out_dir work/pipeline/repositioning_inputs_all_organisms
python upstream/pipeline/map_mouse_ortholog_disease_signatures.py
python upstream/pipeline/compact_disease_signatures.py --input work/pipeline/repositioning_inputs_mouse_ortholog/disease_signatures.tsv --output work/pipeline/repositioning_inputs_mouse_ortholog/disease_signatures_compact.tsv
```

Only one-to-one ortholog classes are used. The exact MGI snapshot date was unrecorded. Mapping summaries under `signatures/` document the study counts. The compact file can also be recovered by concatenating the decompressed ArrayExpress, GEO and TCGA files in that order with a single header. Preserve line endings for checksum verification.

## Drug resources and reference relationships

Place ChEMBL 36 SQLite in `work/pipeline/prepared_inputs/chembl_36_sqlite/chembl_36.db`. Place the decompressed GSE70138 Level 5 COMPZ GCTX in `work/pipeline/prepared_inputs/lincs_gse70138/`. Place the GSE70138 gene, signature and perturbation metadata files dated 2017-03-06 and `BIOGRID-ALL-5.0.257.tab3.zip` under `work/pipeline/supplementary_data/`. The preparation scripts accept path overrides. The indication script takes the SQLite filename as its positional argument.

```sh
python upstream/pipeline/prepare_chembl_inputs.py
python upstream/pipeline/prepare_lincs_drug_signatures.py
python upstream/pipeline/prepare_biogrid_ppi.py
python upstream/pipeline/indication_reference.py work/pipeline/prepared_inputs/chembl_36_sqlite/chembl_36.db
```

ChEMBL structures provide InChIKey mappings for LINCS. Drug targets support A4. The separate indication script checks 4,176 phase ≥3 and 1,124 phase 4 disease–drug pairs against S2 and S2b. Indication labels are used for evaluation. Archived drug resources can be identified by the checksums in [resource_checksums.tsv](../signatures/resource_checksums.tsv).

## Catalog screening and scoring

With the original schema and prepared resources, run the applicability assessment separately from scoring. The 11-unit scoring example uses the four settings in [parameter_settings.json](../robustness/parameter_settings.json).

```sh
python applicability/run_algorithm_benchmark.py --drug_signatures work/pipeline/prepared_inputs/drug_signatures_lincs_gse70138.tsv.gz --drug_targets work/pipeline/prepared_inputs/drug_targets.tsv
python robustness/rescore.py --setting all
```

To restrict scoring to the GSE25101 example, use the following command.

```sh
python scoring/core/drug_repositioning_pipeline.py --disease_signatures minimal_demo/expression/frozen_disease_signature.tsv --drug_signatures work/pipeline/prepared_inputs/drug_signatures_lincs_gse70138.tsv.gz --drug_targets work/pipeline/prepared_inputs/drug_targets.tsv --ppi_edges work/pipeline/prepared_inputs/ppi_edges_biogrid.tsv --out_dir outputs/gse25101_scores
```

New scores are written under `outputs/`. The offline evaluation reads the archived complete scores, preserving the original benchmark across runs. Use the primary benchmark evaluator for the study-specific ranking conventions and inclusion rules.
