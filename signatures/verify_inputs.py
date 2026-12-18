"""Rebuild gene selection, fallback and overlap counts from compact inputs."""
from pathlib import Path
import hashlib
import re
import sys

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT/'scoring'))
from core import drug_repositioning_pipeline as core


def inspect_source(path, drug_genes):
    fields = ['source','dataset_id','disease_id','contrast_id','gene','logFC','FDR','pvalue']
    raw_input = pd.read_csv(path, sep='\t', usecols=fields, float_precision='round_trip')
    inputs = core.prepare_disease_signatures(raw_input)
    cfg = core.PipelineConfig(disease_signatures=path, drug_signatures=HERE/'lincs_genes.tsv',
                              out_dir=ROOT/'outputs/quality')
    rows = []
    for _,g in inputs.groupby('signature_id',sort=False):
        k=re.sub('_+', '_', g.contrast_id.iloc[0]).casefold();sel,up,down=core.select_signature_genes(g,cfg)
        raw=g[(g.FDR.fillna(1)<=.05)&g.logFC.abs().ge(.25)] if g.FDR.notna().any() else g[g.logFC.abs().ge(.25)]
        pre_cap=pd.concat([raw[raw.logFC>0].nlargest(250,'logFC'),raw[raw.logFC<0].assign(absfc=lambda x:x.logFC.abs()).nlargest(250,'absfc')]) if len(raw)>500 else raw
        rows.append(dict(key=k,n_loaded_genes=len(g),n_threshold_genes=len(raw),n_selected_genes=len(sel),n_up_genes=len(up),n_down_genes=len(down),fallback_required=len(pre_cap)<20,n_compact_expression_overlap=len(set(g.gene)&drug_genes),n_selected_expression_overlap=len(set(sel.gene)&drug_genes)))

    print(path.name, len(raw_input), 'compact records,', len(inputs), 'loaded genes,', len(rows), 'units.', flush=True)
    return pd.DataFrame(rows)


def main():
    genes = set(pd.read_csv(HERE/'lincs_genes.tsv', sep='\t').gene)
    assert len(genes) == 12328
    digest = hashlib.sha256()
    sources = [HERE/(name+'.tsv.gz') for name in ['arrayexpress','geo','tcga']]
    import gzip
    for i, path in enumerate(sources):
        with gzip.open(path, 'rb') as f:
            if i:
                next(f)
            for block in iter(lambda: f.read(1 << 20), b''):
                digest.update(block)
    checks = pd.read_csv(HERE/'resource_checksums.tsv', sep='\t').set_index('filename')
    assert digest.hexdigest() == checks.loc['disease_signatures_compact.tsv','sha256']
    results = pd.concat([inspect_source(path, genes) for path in sources]).set_index('key')
    expected = pd.read_csv(ROOT/'tables/Table_S7_technical_readiness.tsv', sep='\t').set_index('key')
    ref = expected.loc[expected.has_compact_input, results.columns].copy()
    ref['fallback_required'] = ref.fallback_required.astype(bool)
    pd.testing.assert_frame_equal(results.sort_index(), ref.sort_index(), check_dtype=False)
    out = ROOT/'outputs/quality'
    out.mkdir(parents=True, exist_ok=True)
    results.to_csv(out/'selected_input_counts.tsv', sep='\t')
    print('All compact signatures agree with the archived technical assessment.')


if __name__ == '__main__':
    main()
