# Data sources and attribution

The preparation methods and recorded versions appear in [Supplementary Table S1](tables/Table_S1_upstream_methods.tsv). Dataset accessions and comparison-level provenance appear in [Supplementary Table S5](tables/Table_S5_unit_inclusion.tsv) and [Supplementary Table S5b](tables/Table_S5b_catalog_species_provenance.tsv). The paths in [the frozen input manifest](data/source_manifest.tsv) identify upstream project artifacts and provide provenance for the packaged tables.

| Resource | Public access and use |
| --- | --- |
| GEO | [NCBI Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/geo/). Disease expression source, including the [GSE25101 case study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25101). |
| ArrayExpress | [ArrayExpress collection at EMBL-EBI BioStudies](https://www.ebi.ac.uk/biostudies/arrayexpress). Disease expression source. |
| TCGA-Xena | [UCSC Xena](https://xenabrowser.net/). TCGA cohort and expression data. |
| LINCS | [GSE70138](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138), Level 5 COMPZ data. Drug perturbation inputs. |
| ChEMBL | [ChEMBL 36 release](https://doi.org/10.6019/CHEMBL.database.36), EMBL-EBI. Target and drug-indication source. |
| BioGRID | [BioGRID downloads](https://thebiogrid.org/download.php). Release 5.0.257 human physical interaction data. |
| MGI | [Mouse Genome Informatics](https://www.informatics.jax.org/), HOM_MouseHumanSequence report. Mouse-to-human ortholog mapping. The source snapshot version was not recorded. |

The [GSE25101 expression example](minimal_demo/expression/README.md) identifies the exact public Series Matrix and GPL6947 annotation inputs by filename and checksum. It also supplies the comparison's sample grouping and compact signature.

## ChEMBL-derived extracts

ChEMBL 36 data are from EMBL-EBI and are available under the [Creative Commons Attribution–ShareAlike 3.0 Unported license](https://creativecommons.org/licenses/by-sa/3.0/). See [ChEMBL's licensing and attribution guidance](https://chembl.github.io/chembl-licensing/).

This manuscript's ChEMBL-derived reference extracts include `tables/Table_S2_reference_relationships.tsv`, `tables/Table_S2b_phase4_relationships.tsv` and `minimal_demo/reference_positives.tsv`. The case-study hit and tie tables also report ChEMBL-derived fields. The extracts use study-specific phase filters, disease mapping and deduplication. Their phase fields represent drug–indication records and should be interpreted using the manuscript's reference definition.
