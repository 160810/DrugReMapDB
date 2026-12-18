"""Construct and verify the compact GSE25101 signature from limma results."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
META = {
    'source': 'geo',
    'dataset_id': 'GSE25101',
    'disease_id': 'ankylosing spondylitis',
    'contrast_id': 'CMP_GEO_HS_GSE25101_N_D_overall__Ankylosing_spondylitis_vs_Normal',
    'organism': 'Homo sapiens',
    'phenotype': 'overall',
    'platform': 'GPL6947',
    'n_case': 16,
    'n_control': 16,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe_results', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()

    probe = pd.read_csv(args.probe_results, sep='\t').rename(columns={'log2FC': 'logFC', 'P': 'pvalue'})
    frozen_de = pd.read_csv(HERE.parents[1] / 'data' / 'F6_full_volcano.tsv', sep='\t')
    significance = probe.FDR.le(.05)
    if (len(probe), int(significance.sum())) != (len(frozen_de), int(frozen_de.fdr.le(.05).sum())):
        raise ValueError('Probe coverage or significant count differs from the case-study plot')

    # Preserve the original import convention for repeated symbols and unmapped probes.
    symbols = probe.GeneSymbol.fillna('').str.strip()
    labels = symbols.mask(symbols.str.lower().isin({'', 'nan', 'none'}), probe.Probe)
    probe['gene'] = labels.mask(labels.duplicated(keep=False), labels + '|' + probe.Probe)
    probe = probe[probe.gene.ne('') & np.isfinite(probe.logFC)].copy()
    weights = probe.logFC.abs() * -np.log10(probe.FDR.fillna(1).clip(lower=1e-300))
    probe['rank_score'] = weights.where(np.isfinite(weights), probe.logFC.abs())
    ranked = probe.sort_values('rank_score', ascending=False, kind='stable')
    compact = ranked.groupby(ranked.logFC.ge(0)).head(500).sort_values('gene')
    compact = compact.assign(**META, comparison_id=META['contrast_id'])

    frozen = pd.read_csv(HERE / 'frozen_disease_signature.tsv', sep='\t')
    pd.testing.assert_frame_equal(
        compact[frozen.columns].reset_index(drop=True),
        frozen.sort_values('gene').reset_index(drop=True),
        check_dtype=False, rtol=0, atol=1e-12,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    compact[frozen.columns].to_csv(args.output, sep='\t', index=False)
    print(f'Verified {len(compact):,} compact signature rows against the frozen scoring input.')


if __name__ == '__main__':
    main()
