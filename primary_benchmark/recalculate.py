"""Recalculate the Figure 4 primary benchmark from complete frozen drug scores."""

import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
NATIVE_COUNTS = {
    'A1_reverse_correlation': 1601,
    'A2_KS_GSEA_reversal': 1601,
    'A3_weighted_RGES_like': 1601,
    'A4_network_propagation': 4383,
}
METRICS = ['ndcg@50', 'AP', 'MRR', 'precision@50', 'precision_lift']
REFERENCE = 'chembl36_phase3plus'
SEED = 20261126
BOOTSTRAPS = 2000
REPLICATES = 1000
TOP_K = 50
SHARED_SIZE = 577


def read(path):
    return pd.read_csv(path, sep='\t', float_precision='round_trip')


def load_inputs():
    for line in (HERE / 'SHA256SUMS').read_text(encoding='ascii').splitlines():
        digest, name = line.split('  ', 1)
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f'Checksum mismatch for {name}')

    units = read(HERE / 'units.tsv').set_index('signature_id')
    scope = (len(units), units.cohort_id.nunique(), units.disease_id.nunique())
    if scope != (69, 52, 46) or not units.index.is_unique:
        raise ValueError(f'Unexpected scope: {scope}')

    references = read(ROOT / 'tables' / 'Table_S2_reference_relationships.tsv')
    positives = references.groupby('disease_id').drug_id.agg(set)
    shared = set(read(ROOT / 'minimal_demo' / 'shared_candidates.tsv').drug_id)
    if len(shared) != SHARED_SIZE:
        raise ValueError('Unexpected shared candidate count')

    scores = read(HERE / 'native_scores.tsv.gz')
    scores = scores.sort_values(['score', 'drug_id'], ascending=[False, True], kind='stable')
    orders = {}
    for (algorithm, signature), group in scores.groupby(['algorithm', 'signature_id']):
        ids = group.drug_id.to_numpy(dtype=str)
        if (len(ids) != NATIVE_COUNTS[algorithm] or len(set(ids)) != len(ids)
                or not np.isfinite(group.score).all() or not shared.issubset(ids)):
            raise ValueError(f'Incomplete candidate coverage for {algorithm}, {signature}')
        orders[algorithm, signature] = ids
    if set(orders) != {(algorithm, signature) for algorithm in NATIVE_COUNTS for signature in units.index}:
        raise ValueError('The four workflow sets do not match the primary analysis units')
    for signature in units.index:
        if set.intersection(*(set(orders[a, signature]) for a in NATIVE_COUNTS)) != set(shared):
            raise ValueError(f'Candidate intersection differs for {signature}')
    return units, positives, shared, orders


def metric_arrays(labels):
    """Apply the manuscript's metric definitions and zero-positive conventions."""
    y = np.atleast_2d(labels).astype(float)
    n = y.shape[1]
    p = y.sum(axis=1)
    k = min(TOP_K, n)
    hits = y[:, :k].sum(axis=1)
    discounts = 1 / np.log2(np.arange(2, k + 2))
    ideal = np.r_[0, np.cumsum(discounts)][np.minimum(p.astype(int), k)]
    precision = hits / k
    return {
        'ndcg@50': np.divide(y[:, :k] @ discounts, ideal, out=np.zeros(len(y)), where=ideal > 0),
        'AP': np.divide((np.cumsum(y, axis=1) * y / np.arange(1, n + 1)).sum(axis=1),
                        p, out=np.full(len(y), np.nan), where=p > 0),
        'MRR': np.where(p > 0, 1 / (np.argmax(y, axis=1) + 1), 0.0),
        'precision@50': precision,
        'precision_lift': np.divide(precision, p / n, out=np.full(len(y), np.nan), where=p > 0),
        'n_positive': p,
        'hit@50': (hits > 0).astype(float),
        'recall@50': np.divide(hits, p, out=np.full(len(y), np.nan), where=p > 0),
    }


def evaluate(units, positives, shared, orders):
    metrics, overlaps = [], []
    for (algorithm, signature), ids in orders.items():
        unit = units.loc[signature]
        shared_ids = ids[np.isin(ids, list(shared))]
        native_top, shared_top = set(ids[:TOP_K]), set(shared_ids[:TOP_K])
        overlaps.append(dict(algorithm=algorithm, signature_id=signature,
                             native_top50_removed=len(native_top - shared),
                             top50_jaccard=len(native_top & shared_top) / len(native_top | shared_top)))
        for space, candidates in [('native', ids), ('shared', shared_ids)]:
            labels = np.isin(candidates, list(positives.loc[unit.disease_id]))
            values = {name: float(value[0]) for name, value in metric_arrays(labels).items()}
            metrics.append(dict(algorithm=algorithm, signature_id=signature, space=space,
                                n_scored_drugs=len(candidates), cohort_id=unit.cohort_id,
                                cluster_id=unit.cluster_id, disease_id=unit.disease_id, **values))
    return pd.DataFrame(metrics), pd.DataFrame(overlaps)


def cluster_ci(values, clusters, rng):
    values = np.asarray(values, dtype=float)
    names, inverse = np.unique(clusters, return_inverse=True)
    sums = np.bincount(inverse, weights=values)
    sizes = np.bincount(inverse)
    counts = rng.multinomial(len(names), np.full(len(names), 1 / len(names)), size=BOOTSTRAPS)
    return np.quantile((counts @ sums) / (counts @ sizes), [.025, .975])


def summarize(metrics):
    rng = np.random.default_rng(SEED)
    estimates, effects = [], []
    for (algorithm, space), group in metrics.groupby(['algorithm', 'space'], sort=True):
        for metric in METRICS:
            valid = group.dropna(subset=[metric])
            low, high = cluster_ci(valid[metric], valid.cluster_id, rng)
            estimates.append(dict(algorithm=algorithm, space=space, metric=metric, n_units=len(valid),
                                  mean=valid[metric].mean(), ci_low=low, ci_high=high))
    for algorithm, group in metrics.groupby('algorithm', sort=True):
        for metric in METRICS:
            wide = group.pivot(index=['signature_id', 'cluster_id'], columns='space', values=metric).dropna()
            delta = wide.shared - wide.native
            low, high = cluster_ci(delta, wide.index.get_level_values('cluster_id'), rng)
            effects.append(dict(algorithm=algorithm, metric=metric, n_pairs=len(delta),
                                mean_delta=delta.mean(), ci_low=low, ci_high=high))
    return pd.DataFrame(estimates), pd.DataFrame(effects)


def random_controls(units, positives, shared, orders):
    rng = np.random.default_rng(SEED + 1)
    signatures = sorted(units.index)
    rows = []
    for algorithm, n in NATIVE_COUNTS.items():
        base = np.sort(orders[algorithm, signatures[0]])
        subsets = np.asarray([rng.choice(n, SHARED_SIZE, replace=False) for _ in range(REPLICATES)])
        totals = {
            method: {metric: np.zeros(REPLICATES) for metric in METRICS + ['positive_coverage']}
            for method in ('uniform_size', 'positive_matched')
        }
        for signature in signatures:
            ids = orders[algorithm, signature]
            if set(ids) != set(base):
                raise ValueError(f'Inconsistent native candidate universe for {algorithm}')
            inverse = np.empty(n, dtype=int)
            inverse[np.searchsorted(base, ids)] = np.arange(n)
            reference = positives.loc[units.loc[signature, 'disease_id']]
            positive = np.isin(ids, list(reference))
            target = len(reference & shared)
            pos, neg = np.flatnonzero(positive), np.flatnonzero(~positive)
            matched = np.asarray([
                np.sort(np.r_[rng.choice(pos, target, replace=False),
                              rng.choice(neg, SHARED_SIZE - target, replace=False)])
                for _ in range(REPLICATES)
            ])
            for method, indices in [('uniform_size', np.sort(inverse[subsets], axis=1)),
                                    ('positive_matched', matched)]:
                values = metric_arrays(positive[indices])
                totals[method]['positive_coverage'] += values['n_positive'] > 0
                for metric in METRICS:
                    totals[method][metric] += np.nan_to_num(values[metric])
        for method, values in totals.items():
            coverage = values['positive_coverage']
            frame = pd.DataFrame(dict(
                algorithm=algorithm, control=method, replicate=np.arange(REPLICATES),
                n_units=len(signatures), n_positive_covered_units=coverage.astype(int),
            ))
            for metric, values_sum in values.items():
                denominator = coverage if metric in ('AP', 'precision_lift') else len(signatures)
                frame[metric] = np.divide(values_sum, denominator, out=np.full(REPLICATES, np.nan),
                                          where=np.asarray(denominator) > 0)
            rows.append(frame)
        print(f'Completed both random controls for {algorithm}', flush=True)
    return pd.concat(rows, ignore_index=True)


def verify(actual, expected, keys):
    expected = expected.loc[:, actual.columns]
    pd.testing.assert_frame_equal(
        actual.set_index(keys).sort_index(), expected.set_index(keys).sort_index(),
        check_dtype=False, rtol=0, atol=1e-12,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'outputs' / 'primary_benchmark')
    args = parser.parse_args()
    units, positives, shared, orders = load_inputs()
    metrics, overlaps = evaluate(units, positives, shared, orders)
    estimates, effects = summarize(metrics)
    data = ROOT / 'data'
    expected_metrics = read(data / 'retrieval_metrics_v06.tsv')
    expected_metrics = expected_metrics[expected_metrics.primary_analysis & expected_metrics.scheme.eq(REFERENCE)]
    expected_overlaps = read(data / 'candidate_composition_and_order_audit.tsv')
    expected_overlaps = expected_overlaps[expected_overlaps.signature_id.isin(units.index)]
    primary = "scope == 'primary' and scheme == @REFERENCE"
    verify(metrics, expected_metrics, ['algorithm', 'signature_id', 'space'])
    verify(overlaps, expected_overlaps, ['algorithm', 'signature_id'])
    verify(estimates, read(data / 'retrieval_summary_cluster_ci.tsv').query(primary),
           ['algorithm', 'space', 'metric'])
    verify(effects, read(data / 'paired_cluster_effects.tsv').query(primary), ['algorithm', 'metric'])
    print('Verified 552 metric rows, paired effects, bootstrap intervals and Top-50 overlap.', flush=True)
    controls = random_controls(units, positives, shared, orders)
    verify(controls, read(data / 'random_subset_replicates.tsv'), ['algorithm', 'control', 'replicate'])
    print(f'Verified {len(controls):,} random-subset replicate rows.')

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, frame in [('retrieval_metrics', metrics), ('bootstrap_summary', estimates),
                        ('paired_effects', effects), ('top50_overlap', overlaps),
                        ('random_subset_replicates', controls)]:
        frame.to_csv(args.output_dir / f'{name}.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
