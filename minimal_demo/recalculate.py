"""Recalculate retrieval metrics for the frozen GSE25101 score example.

Uses only Python's standard library. It does not rerun transcriptomic scoring;
it reproduces ranking metrics from the supplied complete, frozen score table.
"""
from pathlib import Path
import csv
import math

HERE = Path(__file__).resolve().parent
K = 50


def read_tsv(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def metrics(ranked, positives, k=K):
    n = len(ranked)
    pos = set(r.drug_id for r in ranked) & positives
    n_pos = len(pos)
    cutoff = min(k, n)
    top = ranked[:cutoff]
    hit_ranks = [rank for rank, row in enumerate(ranked, 1) if row.drug_id in pos]
    top_hits = sum(row.drug_id in pos for row in top)
    dcg = sum(1.0 / math.log2(rank + 1) for rank, row in enumerate(top, 1) if row.drug_id in pos)
    ideal_n = min(n_pos, cutoff)
    idcg = sum(1.0 / math.log2(rank + 1) for rank in range(1, ideal_n + 1))
    ndcg = dcg / idcg if idcg else 0.0
    ap = (sum(i / rank for i, rank in enumerate(hit_ranks, 1)) / n_pos) if n_pos else float('nan')
    precision = top_hits / cutoff if cutoff else float('nan')
    random_precision = n_pos / n if n else float('nan')
    return {
        'n_candidates': n,
        'n_reference_positives': n_pos,
        'hit@50': int(top_hits > 0),
        'precision@50': precision,
        'recall@50': top_hits / n_pos if n_pos else float('nan'),
        'ndcg@50': ndcg if cutoff else float('nan'),
        'AP': ap,
        'MRR': 1.0 / hit_ranks[0] if hit_ranks else 0.0,
        'precision_lift': precision / random_precision if random_precision else float('nan'),
    }


def main():
    shared = {row['drug_id'] for row in read_tsv(HERE / 'shared_candidates.tsv')}
    positives = {row['drug_id'] for row in read_tsv(HERE / 'reference_positives.tsv')}
    scores = {}
    with (HERE / 'frozen_scores.tsv').open(encoding='utf-8-sig', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            scores.setdefault(row['algorithm'], []).append((row['drug_id'], float(row['score'])))

    results = []
    top50 = {}
    ranked_by_algorithm = {}
    for algorithm, pairs in sorted(scores.items()):
        native = sorted(pairs, key=lambda item: (-item[1], item[0]))
        shared_ranked = sorted((item for item in pairs if item[0] in shared), key=lambda item: (-item[1], item[0]))
        ranked_by_algorithm[algorithm] = native
        top50[(algorithm, 'native')] = {drug_id for drug_id, _ in native[:K]}
        top50[(algorithm, 'shared')] = {drug_id for drug_id, _ in shared_ranked[:K]}
        for space, ranked_pairs in [('native', native), ('shared', shared_ranked)]:
            ranked = [type('RankedDrug', (), {'drug_id': drug_id}) for drug_id, _ in ranked_pairs]
            values = metrics(ranked, positives)
            results.append({'algorithm': algorithm, 'space': space, **values})

    fields = ['algorithm', 'space', 'n_candidates', 'n_reference_positives', 'hit@50', 'precision@50',
              'recall@50', 'ndcg@50', 'AP', 'MRR', 'precision_lift']
    with (HERE / 'recomputed_metrics.tsv').open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for row in results:
            writer.writerow({key: (format(value, '.12g') if isinstance(value, float) and math.isfinite(value) else value)
                             for key, value in row.items()})

    print('GSE25101 frozen-score metrics:')
    for row in results:
        if row['space'] == 'native':
            print(row['algorithm'], 'native', f"NDCG@50={row['ndcg@50']:.6f}",
                  f"AP={row['AP']:.6f}", f"MRR={row['MRR']:.6f}",
                  f"Precision@50={row['precision@50']:.6f}")
    a4 = 'A4_network_propagation'
    shared_positive_hits = positives & top50[(a4, 'native')]
    a4_scores = dict(ranked_by_algorithm[a4])
    hit_scores = {a4_scores[drug_id] for drug_id in shared_positive_hits}
    if len(hit_scores) == 1 and shared_positive_hits:
        score = next(iter(hit_scores))
        positions = [i for i, (drug_id, value) in enumerate(ranked_by_algorithm[a4], 1) if value == score]
        print(f'A4 exact-score tie block: positions {min(positions)}-{max(positions)}; size={len(positions)}; '
              f'reference-positive drugs in Top-50={len(shared_positive_hits)}')
    else:
        print('A4 Top-50 reference-positive drugs:', len(shared_positive_hits))
    print('Wrote recomputed_metrics.tsv')


if __name__ == '__main__':
    main()
