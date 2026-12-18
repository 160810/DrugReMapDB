from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from scipy.spatial.distance import cosine
from scipy.stats import spearmanr


CORE_ROOT = Path(__file__).resolve().parents[1]
if str(CORE_ROOT) not in sys.path:
    sys.path.insert(0, str(CORE_ROOT))

from core import drug_repositioning_pipeline as core  # noqa: E402


@dataclass
class ValidationResult:
    algorithm: str
    case_id: str
    core_value: float
    independent_value: float
    absolute_error: float
    tolerance: float
    independent_reference: str

    @property
    def passed(self) -> bool:
        return self.absolute_error <= self.tolerance


def _cfg(tmp_path: Path) -> core.PipelineConfig:
    return core.PipelineConfig(
        disease_signatures=tmp_path / "disease.tsv",
        drug_signatures=tmp_path / "drug.tsv",
        out_dir=tmp_path,
        min_common_genes=3,
        min_gene_set_size=2,
        top_n_genes=10,
        rwr_restart=0.5,
        rwr_max_iter=1000,
        rwr_tol=1e-13,
    )


def _result(algorithm: str, case_id: str, actual: float, expected: float, reference: str) -> ValidationResult:
    error = abs(float(actual) - float(expected))
    return ValidationResult(algorithm, case_id, float(actual), float(expected), error, 1e-10, reference)


def validate_a1(tmp_path: Path) -> list[ValidationResult]:
    cfg = _cfg(tmp_path)
    disease = pd.DataFrame(
        {"gene": ["G1", "G2", "G3", "G4", "G5"], "logFC": [1, 2, 3, 4, 5], "FDR": 0.01, "pvalue": 0.001}
    )
    rows = []
    for drug_id, values in (("inverse", [-1, -2, -3, -4, -5]), ("same", [1, 2, 3, 4, 5])):
        rows.extend(
            {"drug_id": drug_id, "drug_name": drug_id, "gene": gene, "drug_logFC": value}
            for gene, value in zip(disease["gene"], values)
        )
    drugs = pd.DataFrame(rows)
    scored = core.reverse_correlation_score(disease, drugs, cfg).set_index("drug_id")
    results = []
    for drug_id, values in (("inverse", [-1, -2, -3, -4, -5]), ("same", [1, 2, 3, 4, 5])):
        expected = -spearmanr(disease["logFC"].to_numpy(), np.asarray(values)).statistic
        results.append(_result("A1_reverse_correlation", drug_id, scored.loc[drug_id, "score"], expected, "scipy.stats.spearmanr"))
    return results


def _independent_unweighted_es(ranked_genes: list[str], gene_set: set[str]) -> float:
    n = len(ranked_genes)
    hit_positions = {index for index, gene in enumerate(ranked_genes) if gene in gene_set}
    nh = len(hit_positions)
    running = 0.0
    extrema = [0.0]
    for index in range(n):
        running += 1.0 / nh if index in hit_positions else -1.0 / (n - nh)
        extrema.append(running)
    return max(extrema, key=abs)


def validate_a2(tmp_path: Path) -> list[ValidationResult]:
    cfg = _cfg(tmp_path)
    up = ["G1", "G2"]
    down = ["G7", "G8"]
    rankings = {
        "good_reversal": ["G7", "G8", "G3", "G4", "G5", "G6", "G1", "G2"],
        "bad_reversal": ["G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8"],
    }
    rows = []
    for drug_id, ranking in rankings.items():
        rows.extend(
            {
                "drug_id": drug_id,
                "drug_name": drug_id,
                "gene": gene,
                "drug_logFC": float(len(ranking) - rank),
            }
            for rank, gene in enumerate(ranking)
        )
    scored = core.ks_gsea_reversal_score(up, down, pd.DataFrame(rows), cfg).set_index("drug_id")
    results = []
    for drug_id, ranking in rankings.items():
        expected = _independent_unweighted_es(ranking, set(down)) - _independent_unweighted_es(ranking, set(up))
        results.append(_result("A2_KS_GSEA_reversal", drug_id, scored.loc[drug_id, "score"], expected, "independent rank-position running-sum implementation"))
    return results


def validate_a3(tmp_path: Path) -> list[ValidationResult]:
    cfg = _cfg(tmp_path)
    disease = pd.DataFrame(
        {
            "gene": ["G1", "G2", "G3", "G4"],
            "logFC": [2.0, 1.0, -1.0, -2.0],
            "FDR": [0.01, 0.01, 0.01, 0.01],
            "pvalue": [0.001] * 4,
        }
    )
    drug_values = np.asarray([-2.0, -1.0, 1.0, 2.0])
    drugs = pd.DataFrame(
        {
            "drug_id": "inverse",
            "drug_name": "inverse",
            "gene": disease["gene"],
            "drug_logFC": drug_values,
        }
    )
    actual = core.weighted_rges_score(disease, drugs, cfg).iloc[0]["score"]
    disease_weight = disease["logFC"].to_numpy() * -np.log10(disease["FDR"].to_numpy())
    expected = 1.0 - cosine(-disease_weight, drug_values)
    return [_result("A3_weighted_RGES_like", "inverse", actual, expected, "scipy.spatial.distance.cosine")]


def validate_a4(tmp_path: Path) -> list[ValidationResult]:
    cfg = _cfg(tmp_path)
    ppi = pd.DataFrame(
        {"gene_a": ["G1", "G2"], "gene_b": ["G2", "G3"], "weight": [1.0, 1.0]}
    )
    targets = pd.DataFrame({"drug_id": ["near", "far"], "gene": ["G1", "G3"]})
    disease = pd.DataFrame(
        {"gene": ["G1"], "logFC": [2.0], "FDR": [0.01], "pvalue": [0.001]}
    )
    network = core.build_gene_network(ppi, targets["gene"])
    scored = core.network_score(disease, targets, network, cfg).set_index("drug_id")

    graph = nx.Graph()
    graph.add_weighted_edges_from([("G1", "G2", 1.0), ("G2", "G3", 1.0)])
    personalization = {node: float(node == "G1") for node in graph.nodes}
    pagerank = nx.pagerank(
        graph,
        alpha=1.0 - cfg.rwr_restart,
        personalization=personalization,
        dangling=personalization,
        max_iter=cfg.rwr_max_iter,
        tol=cfg.rwr_tol,
        weight="weight",
    )
    return [
        _result("A4_network_propagation", drug_id, scored.loc[drug_id, "score"], pagerank[target], "networkx.pagerank with matched restart/personalization")
        for drug_id, target in (("near", "G1"), ("far", "G3"))
    ]


def run_all_validation_cases(tmp_path: Path) -> list[ValidationResult]:
    results = []
    for function in (validate_a1, validate_a2, validate_a3, validate_a4):
        results.extend(function(tmp_path))
    return results

