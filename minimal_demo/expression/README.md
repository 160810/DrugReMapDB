# GSE25101 expression-to-signature example

This example recreates the prepared disease signature for the ankylosing-spondylitis versus normal comparison from the deposited expression matrix. The comparison includes 16 case and 16 control samples.

## Public inputs

Download the two files below. The checksums identify the archived inputs used to validate this example.

| Input | SHA-256 |
| --- | --- |
| [GSE25101_series_matrix.txt.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE25nnn/GSE25101/matrix/GSE25101_series_matrix.txt.gz) | `3a8ce45fd38ea636043b8b64b0c04349cf224196f79d947a97a5a3da74010422` |
| [GPL6947.annot.gz](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6947/annot/GPL6947.annot.gz) | `244c4ef6394abd8c87309318f3f27e9e63c45d2d1c3e89303818f1f63a290824` |

`sample_groups.tsv` records the comparison assignments by public GEO sample accession. `frozen_disease_signature.tsv` contains the 1,000 compact records passed to the scoring pipeline. Checksums for these two packaged files appear in `SHA256SUMS`.

## Run

Install [limma](https://bioconductor.org/packages/limma/) for your version of R. This example was validated with R 4.5.1 and limma 3.64.1. Run the following from the repository root with the public downloads saved under `outputs/gse25101/` and the Python dependencies from `requirements.txt` installed.

```sh
Rscript minimal_demo/expression/run_limma.R outputs/gse25101/GSE25101_series_matrix.txt.gz outputs/gse25101/GPL6947.annot.gz minimal_demo/expression/sample_groups.tsv outputs/gse25101/probe_de.tsv
python minimal_demo/expression/rebuild_signature.py outputs/gse25101/probe_de.tsv outputs/gse25101/compact_signature.tsv
```

`run_limma.R` applies the GEO import and contrast procedure used in the project. GSE25101 retained its deposited expression scale. The case-minus-control contrast uses limma with empirical Bayes moderation and Benjamini–Hochberg adjustment over the tested probes. The output has 18,168 probe-level results, of which 383 meet FDR ≤ 0.05.

`rebuild_signature.py` preserves the original probe-to-feature conventions, ranks finite effects by the recorded effect-and-FDR rule and verifies the compact output against the frozen scoring input. To calculate new A1–A4 scores, the compact signature must be paired with the corresponding drug signatures, drug targets and interaction network described in [Supplementary Table S1](../../tables/Table_S1_upstream_methods.tsv). The [frozen-score example](../README.md) recalculates retrieval metrics separately.
