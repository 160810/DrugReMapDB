"""Compare catalog screening, actual outputs and technical endpoint discrimination."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'outputs/quality'
DATA = ROOT / 'data'


def read(p):
    return pd.read_csv(p, sep='\t')


def normalized(ids):
    return ids.str.replace('_+', '_', regex=True).str.casefold()


def save(frame, name):
    file = name + '.tsv'
    if (DATA / file).exists():
        pd.testing.assert_frame_equal(frame, read(DATA / file), check_dtype=False, atol=1e-10, rtol=1e-10)
    frame.to_csv(OUT / file, sep='\t', index=False)


def auc(y,score):
    y=np.asarray(y,bool);score=np.asarray(score,float);ok=np.isfinite(score);y=y[ok];score=score[ok];p=y.sum();n=len(y)-p
    return float((rankdata(score)[y].sum()-p*(p+1)/2)/(p*n)) if p and n else np.nan


def main():
    technical = read(ROOT / 'tables/Table_S7_technical_readiness.tsv')
    assert technical.key.is_unique and len(technical) == 1919
    catalog = read(DATA / 'workflow_applicability.tsv')
    catalog['key'] = normalized(catalog.unit_id)
    assert not catalog.duplicated(['key', 'algorithm']).any()
    assert set(catalog.key) == set(technical.key)
    assert catalog.algorithm.nunique() == 4 and len(catalog) == 4 * len(technical)
    counts = catalog.groupby('key').is_applicable.sum()
    assert technical.key.map(counts).eq(technical.applicable_algorithm_n).all()
    assert counts.eq(4).sum() == 1824
    observed = read(DATA / 'scored_units.tsv')
    assert set(observed.algorithm) == set(catalog.algorithm)
    n = observed.groupby(normalized(observed.contrast_id)).algorithm.nunique()
    assert technical.key.map(n).fillna(0).eq(technical.n_observed_workflows).all()
    assert technical.all_four_outputs.eq(technical.n_observed_workflows.eq(4)).all()
    assert technical.all_four_outputs.sum() == 1580
    quality = read(OUT / 'unit_quality.tsv').set_index('unit_id')
    for column in ['sample_score', 'deg_signal_score', 'overall_quality']:
        pd.testing.assert_series_equal(technical.unit_id.map(quality[column]), technical[column],
                                       check_names=False, check_dtype=False)
    for label in ['summary', 'unit_labels', 'high_overlap']:
        file = 'quality_sensitivity_' + label + '.tsv'
        pd.testing.assert_frame_equal(read(OUT / file), read(DATA / file))
    noise = read(OUT / 'noise.tsv')
    risk = pd.crosstab(noise.source, noise.noise_variability_label)
    risk = risk.loc[['arrayexpress', 'geo', 'tcga'], ['low_noise_risk','moderate_noise_risk','high_noise_risk']]
    np.testing.assert_array_equal(risk.values, read(DATA / 'F2_noise_proxy.tsv').values[:,1:])
    scope = read(ROOT / 'tables/Table_S5_unit_inclusion.tsv')
    included = (scope.primary_scope & scope.common_four & scope.reference_mapped_primary
                & scope.shared_reference_positives.gt(0))
    assert included.eq(scope.primary_analysis).all()
    assert set(scope.loc[included,'signature_id']) == set(read(ROOT / 'primary_benchmark/units.tsv').signature_id)
    technical['input_evidence_score']=(.25*technical.sample_score+.35*technical.deg_signal_score)/.60
    technical['min_group_size']=technical[['n_group_a','n_group_b']].apply(pd.to_numeric,errors='coerce').min(axis=1)

    perf=[]
    for source,group in [('all',technical)]+list(technical.groupby('source')):
        for endpoint,subset in [('all_four_outputs',group),('no_default_fallback',group[group.has_compact_input])]:
            y=subset.all_four_outputs if endpoint=='all_four_outputs' else ~subset.fallback_required.astype(bool)
            for predictor in ['input_evidence_score','min_group_size','n_compact_expression_overlap']:
                values=subset[predictor].fillna(0)
                perf.append(dict(source=source,endpoint=endpoint,predictor=predictor,n_units=len(subset),n_positive=int(y.sum()),n_negative=int((~y).sum()),auroc=auc(y,values),interpretation='technical endpoint; not independent expert quality truth'))
    save(pd.DataFrame(perf),'readiness_baseline_comparison')

    print('Verified 1,919 quality records, 7,676 applicability records, primary eligibility and',len(perf),'AUROCs.')


if __name__ == '__main__':
    main()
