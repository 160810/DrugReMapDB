# DrugReMapDB study metadata

This extract links the three data sources to cohort, sample and comparison records. It covers the complete study catalog. Primary analysis eligibility is documented in [Table S5](../tables/Table_S5_unit_inclusion.tsv). Files use UTF-8, tab separators and a header row. See the [data dictionary](data_dictionary.tsv) for field definitions. Empty fields and historical slash placeholders indicate unavailable information unless specified otherwise.

| File | Records | Contents |
| --- | ---: | --- |
| [01](01_source_meta.tsv) | 3 | TCGA-Xena, GEO and ArrayExpress. Original source IDs are preserved. |
| [02](02_publication_meta.tsv) | 51 | Linked publication registry entries with partial bibliographic coverage. Additional PubMed identifiers appear in 03. |
| [03](03_cohort_meta.tsv) | 706 | Cohort, accession, organism, platform and study metadata. |
| [04](04_sample_meta.tsv) | 29,290 | Sample record keys, cohort membership and public GEO sample accessions where available. |
| [05](05_sample_attribute.tsv) | 66,472 | Selected assay, organism and specimen annotations for 28,389 sample records. |
| [06](06_comparison_meta.tsv) | 1,919 | Group definitions, group sizes, methods and a direct link from comparison_id to unit_id in [S7](../tables/Table_S7_technical_readiness.tsv). |
| [07](07_comparison_sample_map.tsv) | 89,083 | Membership of sample records in the two groups of each contrast. |

## Interpretation and joins

Join 01 to 03 by `source_id`. Use a left join from 03 to 02 on `publication_id` because coverage is partial. Use `cohort_id` for 03, 04 and 06. GSE39413 occurs in two processing branches, so the 706 cohort records have 705 distinct accession strings. Species assignments are documented in [S5b](../tables/Table_S5b_catalog_species_provenance.tsv).

Use 04 to count sample records. There are 28,689 sample keys in 07 and 601 additional catalog records in 04. A sample may participate in multiple comparisons. Count included rows of 07 by `comparison_id` and `group_label`, matching labels exactly to 06. All 1,919 comparisons reproduce both recorded group sizes. Sample counts describe records and should not be interpreted as counts of distinct people.

The historical `sample_size_total` field sums to 28,928. It differs from the count of registered sample records in 25 cohorts. Both quantities are retained in [the discrepancy list](cohort_size_differences.tsv). The reported 29,290 records are the row count of 04 and the sum of `n_sample_records` in 03. The reasons for individual discrepancies have not been established.

## Release scope

Sample keys are random and specific to this release. Use them only within 04, 05 and 07. Original sample names, patient identifiers, participant-level demographic and outcome fields, local paths and free-text notes are excluded. Public GSM accessions remain available for GEO verification. The release retains study comparison labels and group definitions. The two blank note columns preserve compatibility with the research scripts.

File 05 retains only eight source attributes. GEO contributes `Sample_organism_ch1`, `Sample_molecule_ch1` and `Sample_platform_id`. ArrayExpress contributes `Material Type`, `Technology Type`, `Characteristics[organism]` and `Array Design REF`. TCGA-Xena contributes `sample_type`. Source coverage varies. Attribute IDs have been regenerated for the extract.

The metadata readers in the applicability and signature workflows can load 01, 03 and 06 with this directory as their schema directory. Full differential-expression processing requires separate inputs. See the [upstream instructions](../upstream/README.md) and [data sources](../DATA_SOURCES.md).

## Verification

From the repository root run `python metadata/verify_metadata.py` with standard Python 3.12. The check reads the metadata, Table 1 and S7. This directory has its own SHA-256 manifest. It can be checked independently of the original repository manifest.
