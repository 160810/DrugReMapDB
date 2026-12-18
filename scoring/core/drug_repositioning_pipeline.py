#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Drug repositioning evaluation pipeline for a multi-source disease molecular phenotype database.

This script is designed for the user's current database structure:
    - TCGA / GEO-GDS / ArrayExpress / literature disease differential expression results
    - Drug perturbation signatures, e.g. LINCS/CMap/iLINCS processed signatures
    - Optional drug-target relationships
    - Optional PPI / gene-gene network for network propagation
    - Optional gold-standard drug-disease pairs for evaluation

Recommended minimal input tables
===============================

1) disease_signatures.tsv
Required columns:
    source          e.g. TCGA, GEO, GDS, ArrayExpress, Literature
    dataset_id      e.g. TCGA-BRCA, GSEXXXXX, E-MTAB-XXXX
    disease_id      unified disease name/code, e.g. breast_cancer
    contrast_id     e.g. tumor_vs_normal, stageIII_vs_stageI, disease_vs_control
    gene            gene symbol or Entrez ID, but must match drug_signature gene IDs
    logFC           differential expression log fold-change
    pvalue          optional but recommended
    FDR             adjusted p-value, optional but recommended

Optional columns:
    species, phenotype, platform, n_case, n_control

2) drug_signatures.tsv
Required columns:
    drug_id         unified drug ID/name, e.g. DrugBank ID, LINCS perturbagen ID, or normalized name
    gene            same gene identifier type as disease_signatures.tsv
    logFC           drug perturbation logFC; positive = upregulated after drug, negative = downregulated

Optional columns:
    drug_name, cell_line, dose, time, perturbation_id

If there are multiple perturbation signatures for one drug, this script aggregates them by median logFC per gene.

3) gold_standard.tsv, optional but strongly recommended
Required columns:
    disease_id
    drug_id
Optional:
    label           1 for known/positive therapeutic relation. If absent, all rows are treated as positives.
    evidence_source e.g. DrugCentral, repoDB, ClinicalTrials, DrugBank

4) drug_targets.tsv, required for the network algorithm
Required columns:
    drug_id
    gene
Optional:
    target_type, evidence

5) ppi_edges.tsv, optional
Required columns:
    gene_a
    gene_b
Optional:
    weight          default = 1

Main algorithms
===============
A1. Reverse correlation score
A2. CMap/KS/GSEA-like rank-based reversal score
A3. Weighted RGES-like transcriptome reversal score
A4. Drug-target-disease network propagation score, with direct target-overlap fallback

Main evaluation outputs
=======================
    scores_all_algorithms.tsv
    top_drugs_by_signature.tsv
    evaluation_by_signature.tsv
    evaluation_summary.tsv
    cross_source_jaccard.tsv
    source_algorithm_matrix.tsv

Example command
===============
python drug_repositioning_pipeline.py ^
  --disease_signatures disease_signatures.tsv ^
  --drug_signatures drug_signatures.tsv ^
  --gold_standard gold_standard.tsv ^
  --drug_targets drug_targets.tsv ^
  --ppi_edges ppi_edges.tsv ^
  --out_dir results_repositioning ^
  --fdr_cutoff 0.05 ^
  --lfc_cutoff 0.25 ^
  --top_n_genes 250 ^
  --eval_ks 10,20,50,100
"""

from __future__ import annotations

import argparse
import itertools
import logging
import math
import os
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

try:
    from scipy import sparse
    from scipy.stats import spearmanr
except Exception:  # pragma: no cover
    sparse = None
    spearmanr = None

try:
    from sklearn.metrics import average_precision_score, roc_auc_score
except Exception:  # pragma: no cover
    average_precision_score = None
    roc_auc_score = None


# -----------------------------
# Configuration
# -----------------------------

@dataclass
class PipelineConfig:
    disease_signatures: Path
    drug_signatures: Path
    out_dir: Path
    gold_standard: Optional[Path] = None
    drug_targets: Optional[Path] = None
    ppi_edges: Optional[Path] = None
    fdr_cutoff: float = 0.05
    lfc_cutoff: float = 0.25
    top_n_genes: int = 250
    min_common_genes: int = 30
    min_gene_set_size: int = 10
    eval_ks: Tuple[int, ...] = (10, 20, 50, 100)
    top_output_n: int = 100
    rwr_restart: float = 0.50
    rwr_max_iter: int = 100
    rwr_tol: float = 1e-9
    max_signatures: Optional[int] = None
    max_drugs: Optional[int] = None


# -----------------------------
# IO utilities
# -----------------------------

def setup_logger(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.StreamHandler(),
            logging.FileHandler(out_dir / "pipeline.log", encoding="utf-8")
        ],
    )


def read_table(path: Path) -> pd.DataFrame:
    if path is None:
        return pd.DataFrame()
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Input file does not exist: {path}")
    suffix = path.suffix.lower()
    if suffix in [".xlsx", ".xls"]:
        return pd.read_excel(path)
    # auto-detect sep
    return pd.read_csv(path, sep=None, engine="python")


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)
    logging.info("Wrote %s rows to %s", len(df), path)


def normalize_colnames(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df.columns = [str(c).strip().replace(" ", "_") for c in df.columns]
    return df


def normalize_gene(x: object) -> str:
    if pd.isna(x):
        return ""
    return str(x).strip().upper()


def normalize_id(x: object) -> str:
    if pd.isna(x):
        return ""
    s = str(x).strip()
    s = re.sub(r"\s+", "_", s)
    return s


def require_columns(df: pd.DataFrame, cols: Sequence[str], table_name: str) -> None:
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(f"{table_name} is missing required columns: {missing}. Existing columns: {list(df.columns)}")


# -----------------------------
# Data loading and cleaning
# -----------------------------

def load_disease_signatures(path: Path) -> pd.DataFrame:
    return prepare_disease_signatures(read_table(path))


def prepare_disease_signatures(frame: pd.DataFrame) -> pd.DataFrame:
    df = normalize_colnames(frame)
    require_columns(df, ["source", "dataset_id", "disease_id", "contrast_id", "gene", "logFC"], "disease_signatures")

    df = df.copy()
    df["source"] = df["source"].map(normalize_id)
    df["dataset_id"] = df["dataset_id"].map(normalize_id)
    df["disease_id"] = df["disease_id"].map(normalize_id)
    df["contrast_id"] = df["contrast_id"].map(normalize_id)
    df["gene"] = df["gene"].map(normalize_gene)
    df["logFC"] = pd.to_numeric(df["logFC"], errors="coerce")

    if "FDR" not in df.columns:
        df["FDR"] = np.nan
    if "pvalue" not in df.columns:
        df["pvalue"] = np.nan

    df["FDR"] = pd.to_numeric(df["FDR"], errors="coerce")
    df["pvalue"] = pd.to_numeric(df["pvalue"], errors="coerce")

    df = df[(df["gene"] != "") & df["logFC"].notna()].copy()
    df["signature_id"] = df["source"] + "|" + df["dataset_id"] + "|" + df["disease_id"] + "|" + df["contrast_id"]

    # In case of duplicate gene rows in one signature, keep the row with smallest FDR if available;
    # otherwise average logFC.
    if df.duplicated(["signature_id", "gene"]).any():
        logging.info("Found duplicated disease signature genes; collapsing by median logFC and min FDR/pvalue.")
        df = (
            df.groupby(["signature_id", "source", "dataset_id", "disease_id", "contrast_id", "gene"], as_index=False)
              .agg(logFC=("logFC", "median"), FDR=("FDR", "min"), pvalue=("pvalue", "min"))
        )

    logging.info("Loaded disease signatures: %s rows, %s signatures, %s diseases",
                 len(df), df["signature_id"].nunique(), df["disease_id"].nunique())
    return df


def load_drug_signatures(path: Path, max_drugs: Optional[int] = None) -> pd.DataFrame:
    df = normalize_colnames(read_table(path))
    require_columns(df, ["drug_id", "gene", "logFC"], "drug_signatures")

    df = df.copy()
    df["drug_id"] = df["drug_id"].map(normalize_id)
    if "drug_name" not in df.columns:
        df["drug_name"] = df["drug_id"]
    df["drug_name"] = df["drug_name"].astype(str).str.strip()
    df["gene"] = df["gene"].map(normalize_gene)
    df["logFC"] = pd.to_numeric(df["logFC"], errors="coerce")
    df = df[(df["drug_id"] != "") & (df["gene"] != "") & df["logFC"].notna()].copy()

    # Aggregate multiple cell line / dose / time / perturbation signatures by median logFC per drug-gene.
    df = (
        df.groupby(["drug_id", "drug_name", "gene"], as_index=False)
          .agg(drug_logFC=("logFC", "median"), n_perturbations=("logFC", "size"))
    )

    if max_drugs is not None:
        keep_drugs = sorted(df["drug_id"].unique())[:max_drugs]
        df = df[df["drug_id"].isin(keep_drugs)].copy()

    logging.info("Loaded drug signatures: %s rows, %s drugs", len(df), df["drug_id"].nunique())
    return df


def load_gold_standard(path: Optional[Path]) -> pd.DataFrame:
    if path is None:
        return pd.DataFrame(columns=["disease_id", "drug_id", "label"])
    df = normalize_colnames(read_table(path))
    require_columns(df, ["disease_id", "drug_id"], "gold_standard")
    df = df.copy()
    df["disease_id"] = df["disease_id"].map(normalize_id)
    df["drug_id"] = df["drug_id"].map(normalize_id)
    if "label" not in df.columns:
        df["label"] = 1
    df["label"] = pd.to_numeric(df["label"], errors="coerce").fillna(1).astype(int)
    df = df[(df["disease_id"] != "") & (df["drug_id"] != "")].drop_duplicates()
    logging.info("Loaded gold standard: %s rows, %s diseases, %s drugs", len(df), df["disease_id"].nunique(), df["drug_id"].nunique())
    return df


def load_drug_targets(path: Optional[Path]) -> pd.DataFrame:
    if path is None:
        return pd.DataFrame(columns=["drug_id", "gene"])
    df = normalize_colnames(read_table(path))
    require_columns(df, ["drug_id", "gene"], "drug_targets")
    df = df.copy()
    df["drug_id"] = df["drug_id"].map(normalize_id)
    df["gene"] = df["gene"].map(normalize_gene)
    df = df[(df["drug_id"] != "") & (df["gene"] != "")].drop_duplicates()
    logging.info("Loaded drug targets: %s rows, %s drugs, %s target genes", len(df), df["drug_id"].nunique(), df["gene"].nunique())
    return df


def load_ppi_edges(path: Optional[Path]) -> pd.DataFrame:
    if path is None:
        return pd.DataFrame(columns=["gene_a", "gene_b", "weight"])
    df = normalize_colnames(read_table(path))
    require_columns(df, ["gene_a", "gene_b"], "ppi_edges")
    df = df.copy()
    df["gene_a"] = df["gene_a"].map(normalize_gene)
    df["gene_b"] = df["gene_b"].map(normalize_gene)
    if "weight" not in df.columns:
        df["weight"] = 1.0
    df["weight"] = pd.to_numeric(df["weight"], errors="coerce").fillna(1.0)
    df = df[(df["gene_a"] != "") & (df["gene_b"] != "") & (df["gene_a"] != df["gene_b"])].drop_duplicates()
    logging.info("Loaded PPI edges: %s rows, %s genes", len(df), len(set(df["gene_a"]) | set(df["gene_b"])))
    return df


# -----------------------------
# Signature preparation
# -----------------------------

def select_signature_genes(sig: pd.DataFrame, cfg: PipelineConfig) -> Tuple[pd.DataFrame, List[str], List[str]]:
    """Return selected significant genes and up/down gene lists for a disease signature."""
    sig = sig.copy()
    sig["abs_logFC"] = sig["logFC"].abs()

    # If FDR exists, use FDR + logFC cutoff. Otherwise use top abs(logFC).
    if sig["FDR"].notna().sum() > 0:
        selected = sig[(sig["FDR"].fillna(1.0) <= cfg.fdr_cutoff) & (sig["abs_logFC"] >= cfg.lfc_cutoff)].copy()
    else:
        selected = sig[sig["abs_logFC"] >= cfg.lfc_cutoff].copy()

    if len(selected) > cfg.top_n_genes * 2:
        # Keep balanced top up and down genes.
        up = selected[selected["logFC"] > 0].nlargest(cfg.top_n_genes, "abs_logFC")
        down = selected[selected["logFC"] < 0].nlargest(cfg.top_n_genes, "abs_logFC")
        selected = pd.concat([up, down], ignore_index=True)

    # If too few genes pass thresholds, fall back to top genes by absolute logFC.
    if len(selected) < cfg.min_gene_set_size * 2:
        selected = sig.nlargest(min(len(sig), cfg.top_n_genes * 2), "abs_logFC").copy()

    up_genes = selected[selected["logFC"] > 0].nlargest(cfg.top_n_genes, "abs_logFC")["gene"].tolist()
    down_genes = selected[selected["logFC"] < 0].nlargest(cfg.top_n_genes, "abs_logFC")["gene"].tolist()

    return selected, up_genes, down_genes


def disease_weight_table(sig: pd.DataFrame) -> pd.DataFrame:
    """Create a disease gene weight table from logFC and FDR/pvalue."""
    sig = sig.copy()
    # Avoid infinite weights; when FDR missing, use abs(logFC) only.
    if sig["FDR"].notna().sum() > 0:
        q = sig["FDR"].fillna(1.0).clip(lower=1e-300)
        significance = -np.log10(q)
        significance = significance.clip(upper=50)
        sig["disease_weight"] = sig["logFC"] * significance
    else:
        sig["disease_weight"] = sig["logFC"]
    return sig[["gene", "logFC", "disease_weight"]].dropna()


# -----------------------------
# Algorithm 1: reverse correlation
# -----------------------------

def reverse_correlation_score(sig: pd.DataFrame, drug_sig: pd.DataFrame, cfg: PipelineConfig) -> pd.DataFrame:
    """Higher score means stronger reversal: score = -Spearman(disease_logFC, drug_logFC)."""
    disease_vec = sig.drop_duplicates("gene").set_index("gene")["logFC"]
    matched = drug_sig[drug_sig["gene"].isin(disease_vec.index)].copy()
    if matched.empty:
        return pd.DataFrame(columns=["drug_id", "drug_name", "score", "n_common_genes"])
    matched["disease_logFC"] = matched["gene"].map(disease_vec)
    merged = matched.dropna(subset=["disease_logFC"])
    if merged.empty:
        return pd.DataFrame(columns=["drug_id", "drug_name", "score", "n_common_genes"])

    rows = []
    for (drug_id, drug_name), g in merged.groupby(["drug_id", "drug_name"], sort=False):
        if len(g) < cfg.min_common_genes:
            continue
        x = g["disease_logFC"].to_numpy(dtype=float)
        y = g["drug_logFC"].to_numpy(dtype=float)
        if np.nanstd(x) == 0 or np.nanstd(y) == 0:
            continue
        if spearmanr is not None:
            corr = spearmanr(x, y, nan_policy="omit").correlation
        else:
            corr = pd.Series(x).corr(pd.Series(y), method="spearman")
        if pd.isna(corr):
            continue
        rows.append({
            "drug_id": drug_id,
            "drug_name": drug_name,
            "score": -float(corr),
            "n_common_genes": int(len(g)),
        })
    return pd.DataFrame(rows)


# -----------------------------
# Algorithm 2: CMap/KS/GSEA-like reversal
# -----------------------------

def gsea_es(ranked_genes: Sequence[str], gene_set: Sequence[str]) -> float:
    """
    Simple unweighted GSEA enrichment score.
    Positive ES: gene set enriched at top of ranked list.
    Negative ES: gene set enriched at bottom of ranked list.
    """
    ranked = list(ranked_genes)
    gene_set = set(gene_set)
    n = len(ranked)
    hits = np.array([g in gene_set for g in ranked], dtype=bool)
    nh = int(hits.sum())
    if nh == 0 or nh == n:
        return 0.0
    hit_step = 1.0 / nh
    miss_step = 1.0 / (n - nh)
    running = np.cumsum(np.where(hits, hit_step, -miss_step))
    max_es = float(np.max(running))
    min_es = float(np.min(running))
    return max_es if abs(max_es) >= abs(min_es) else min_es


def ks_gsea_reversal_score(up_genes: List[str], down_genes: List[str], drug_sig: pd.DataFrame, cfg: PipelineConfig) -> pd.DataFrame:
    """
    CMap-like score:
        drug ranked from most upregulated to most downregulated.
        good reversal means disease-up genes are near drug-down end, and disease-down genes are near drug-up end.
        score = ES(disease_down) - ES(disease_up)
    """
    if len(up_genes) < cfg.min_gene_set_size or len(down_genes) < cfg.min_gene_set_size:
        return pd.DataFrame(columns=["drug_id", "drug_name", "score", "es_down", "es_up", "n_up", "n_down"])

    rows = []
    up_set = set(up_genes)
    down_set = set(down_genes)

    for (drug_id, drug_name), g in drug_sig.groupby(["drug_id", "drug_name"], sort=False):
        g = g.sort_values("drug_logFC", ascending=False)
        ranked_genes = g["gene"].tolist()
        available = set(ranked_genes)
        n_up = len(up_set & available)
        n_down = len(down_set & available)
        if n_up < cfg.min_gene_set_size or n_down < cfg.min_gene_set_size:
            continue
        es_up = gsea_es(ranked_genes, up_set)
        es_down = gsea_es(ranked_genes, down_set)
        score = es_down - es_up
        rows.append({
            "drug_id": drug_id,
            "drug_name": drug_name,
            "score": float(score),
            "es_down": float(es_down),
            "es_up": float(es_up),
            "n_up": int(n_up),
            "n_down": int(n_down),
        })
    return pd.DataFrame(rows)


# -----------------------------
# Algorithm 3: weighted RGES-like reversal
# -----------------------------

def weighted_rges_score(sig: pd.DataFrame, drug_sig: pd.DataFrame, cfg: PipelineConfig) -> pd.DataFrame:
    """
    Weighted transcriptome reversal score.

    disease_weight = logFC * -log10(FDR) if FDR available, otherwise logFC.
    A drug receives a high score when its perturbation logFC is opposite to weighted disease logFC.

    score = -sum(disease_weight * drug_logFC) / sqrt(sum(disease_weight^2) * sum(drug_logFC^2))
    """
    disease_w = disease_weight_table(sig).drop_duplicates("gene").set_index("gene")
    matched = drug_sig[drug_sig["gene"].isin(disease_w.index)].copy()
    if matched.empty:
        return pd.DataFrame(columns=["drug_id", "drug_name", "score", "n_common_genes"])
    matched["disease_weight"] = matched["gene"].map(disease_w["disease_weight"])
    matched["logFC"] = matched["gene"].map(disease_w["logFC"])
    merged = matched.dropna(subset=["disease_weight"])
    if merged.empty:
        return pd.DataFrame(columns=["drug_id", "drug_name", "score", "n_common_genes"])

    rows = []
    for (drug_id, drug_name), g in merged.groupby(["drug_id", "drug_name"], sort=False):
        if len(g) < cfg.min_common_genes:
            continue
        dw = g["disease_weight"].to_numpy(dtype=float)
        dl = g["drug_logFC"].to_numpy(dtype=float)
        denom = math.sqrt(float(np.sum(dw ** 2)) * float(np.sum(dl ** 2)))
        if denom <= 0:
            continue
        score = -float(np.sum(dw * dl)) / denom
        rows.append({
            "drug_id": drug_id,
            "drug_name": drug_name,
            "score": score,
            "n_common_genes": int(len(g)),
        })
    return pd.DataFrame(rows)


# -----------------------------
# Algorithm 4: network propagation / direct target fallback
# -----------------------------

@dataclass
class GeneNetwork:
    genes: List[str]
    gene_to_idx: Dict[str, int]
    adjacency: Optional[object]


def build_gene_network(ppi: pd.DataFrame, extra_genes: Iterable[str]) -> GeneNetwork:
    genes = set(extra_genes)
    if not ppi.empty:
        genes.update(ppi["gene_a"].tolist())
        genes.update(ppi["gene_b"].tolist())
    genes = sorted(g for g in genes if g)
    gene_to_idx = {g: i for i, g in enumerate(genes)}

    if ppi.empty or sparse is None:
        return GeneNetwork(genes=genes, gene_to_idx=gene_to_idx, adjacency=None)

    rows, cols, data = [], [], []
    for _, r in ppi.iterrows():
        a = gene_to_idx.get(r["gene_a"])
        b = gene_to_idx.get(r["gene_b"])
        if a is None or b is None:
            continue
        w = float(r.get("weight", 1.0))
        rows.extend([a, b])
        cols.extend([b, a])
        data.extend([w, w])

    n = len(genes)
    adj = sparse.csr_matrix((data, (rows, cols)), shape=(n, n), dtype=float)
    row_sum = np.asarray(adj.sum(axis=1)).ravel()
    row_sum[row_sum == 0] = 1.0
    inv = sparse.diags(1.0 / row_sum)
    adj_norm = inv @ adj
    return GeneNetwork(genes=genes, gene_to_idx=gene_to_idx, adjacency=adj_norm)


def random_walk_with_restart(seed: np.ndarray, network: GeneNetwork, restart: float, max_iter: int, tol: float) -> np.ndarray:
    if network.adjacency is None:
        return seed.copy()
    p = seed.copy()
    p0 = seed.copy()
    for _ in range(max_iter):
        new_p = restart * p0 + (1.0 - restart) * (network.adjacency.T @ p)
        delta = np.linalg.norm(new_p - p, ord=1)
        p = new_p
        if delta < tol:
            break
    return p


def network_score(
    sig: pd.DataFrame,
    drug_targets: pd.DataFrame,
    network: GeneNetwork,
    cfg: PipelineConfig,
) -> pd.DataFrame:
    """
    If PPI is available, run RWR from disease genes and score drugs by propagated target scores.
    If no PPI is available, fallback to direct target overlap weighted by disease gene weight.
    """
    if drug_targets.empty:
        return pd.DataFrame(columns=["drug_id", "score", "n_targets", "n_scored_targets", "network_mode"])

    sig_w = disease_weight_table(sig)
    sig_w["abs_weight"] = sig_w["disease_weight"].abs()

    seed = np.zeros(len(network.genes), dtype=float)
    direct_weight = {}
    for _, r in sig_w.iterrows():
        gene = r["gene"]
        w = float(r["abs_weight"])
        direct_weight[gene] = max(direct_weight.get(gene, 0.0), w)
        idx = network.gene_to_idx.get(gene)
        if idx is not None:
            seed[idx] += w
    if seed.sum() > 0:
        seed = seed / seed.sum()

    if network.adjacency is not None and seed.sum() > 0:
        gene_scores = random_walk_with_restart(seed, network, cfg.rwr_restart, cfg.rwr_max_iter, cfg.rwr_tol)
        mode = "RWR_PPI"
    else:
        # Direct target overlap fallback. Normalize roughly to 0-1.
        gene_scores = np.zeros(len(network.genes), dtype=float)
        max_w = max(direct_weight.values()) if direct_weight else 1.0
        if max_w <= 0:
            max_w = 1.0
        for gene, w in direct_weight.items():
            idx = network.gene_to_idx.get(gene)
            if idx is not None:
                gene_scores[idx] = w / max_w
        mode = "direct_target_overlap"

    rows = []
    for drug_id, g in drug_targets.groupby("drug_id", sort=False):
        target_scores = []
        for gene in g["gene"].tolist():
            idx = network.gene_to_idx.get(gene)
            if idx is not None:
                target_scores.append(float(gene_scores[idx]))
        if not target_scores:
            continue
        rows.append({
            "drug_id": drug_id,
            "drug_name": drug_id,
            "score": float(np.mean(target_scores)),
            "n_targets": int(g["gene"].nunique()),
            "n_scored_targets": int(len(target_scores)),
            "network_mode": mode,
        })
    return pd.DataFrame(rows)


# -----------------------------
# Evaluation
# -----------------------------

def dcg_at_k(labels: Sequence[int], k: int) -> float:
    labels = np.asarray(labels[:k], dtype=float)
    if labels.size == 0:
        return 0.0
    discounts = 1.0 / np.log2(np.arange(2, labels.size + 2))
    return float(np.sum(labels * discounts))


def ndcg_at_k(labels: Sequence[int], k: int) -> float:
    labels = list(labels)
    ideal = sorted(labels, reverse=True)
    ideal_dcg = dcg_at_k(ideal, k)
    if ideal_dcg == 0:
        return 0.0
    return dcg_at_k(labels, k) / ideal_dcg


def evaluate_one_ranked_list(ranked: pd.DataFrame, positives: set, eval_ks: Tuple[int, ...]) -> Dict[str, float]:
    ranked = ranked.sort_values("score", ascending=False).copy()
    ranked["label"] = ranked["drug_id"].isin(positives).astype(int)
    y_true = ranked["label"].to_numpy(dtype=int)
    y_score = ranked["score"].to_numpy(dtype=float)
    n_pos = int(y_true.sum())
    n_total = int(len(y_true))

    result: Dict[str, float] = {
        "n_scored_drugs": n_total,
        "n_positive_drugs": n_pos,
    }

    for k in eval_ks:
        top = y_true[:k]
        result[f"hit@{k}"] = int(top.sum() > 0)
        result[f"precision@{k}"] = float(top.sum() / max(1, min(k, n_total)))
        result[f"recall@{k}"] = float(top.sum() / max(1, n_pos)) if n_pos > 0 else np.nan
        result[f"ndcg@{k}"] = ndcg_at_k(y_true.tolist(), k)

    if n_pos > 0 and n_pos < n_total and roc_auc_score is not None:
        try:
            result["AUROC"] = float(roc_auc_score(y_true, y_score))
        except Exception:
            result["AUROC"] = np.nan
    else:
        result["AUROC"] = np.nan

    if n_pos > 0 and average_precision_score is not None:
        try:
            result["AUPRC"] = float(average_precision_score(y_true, y_score))
        except Exception:
            result["AUPRC"] = np.nan
    else:
        result["AUPRC"] = np.nan

    return result


def evaluate_scores(scores: pd.DataFrame, gold: pd.DataFrame, cfg: PipelineConfig) -> Tuple[pd.DataFrame, pd.DataFrame]:
    if gold.empty:
        logging.warning("No gold standard provided; skipping known-drug recovery metrics.")
        return pd.DataFrame(), pd.DataFrame()

    pos = gold[gold["label"] == 1].groupby("disease_id")["drug_id"].apply(set).to_dict()
    rows = []
    group_cols = ["algorithm", "signature_id", "source", "dataset_id", "disease_id", "contrast_id"]
    for keys, g in scores.groupby(group_cols, sort=False):
        info = dict(zip(group_cols, keys))
        disease_id = info["disease_id"]
        positives = pos.get(disease_id, set())
        if not positives:
            continue
        metrics = evaluate_one_ranked_list(g, positives, cfg.eval_ks)
        rows.append({**info, **metrics})

    by_sig = pd.DataFrame(rows)
    if by_sig.empty:
        return by_sig, pd.DataFrame()

    metric_cols = [c for c in by_sig.columns if c not in group_cols]
    summary = (
        by_sig.groupby(["algorithm", "source"], as_index=False)[metric_cols]
              .mean(numeric_only=True)
              .sort_values(["algorithm", "source"])
    )
    return by_sig, summary


def compute_cross_source_jaccard(scores: pd.DataFrame, top_k: int = 50) -> pd.DataFrame:
    """Top-K overlap among different signatures for the same disease and algorithm."""
    rows = []
    key_cols = ["algorithm", "disease_id"]
    for (alg, disease), g in scores.groupby(key_cols, sort=False):
        sig_to_drugs = {}
        meta = {}
        for sig_id, s in g.groupby("signature_id"):
            top_drugs = s.sort_values("score", ascending=False)["drug_id"].head(top_k).tolist()
            sig_to_drugs[sig_id] = set(top_drugs)
            first = s.iloc[0]
            meta[sig_id] = {
                "source": first["source"],
                "dataset_id": first["dataset_id"],
                "contrast_id": first["contrast_id"],
            }
        for s1, s2 in itertools.combinations(sig_to_drugs.keys(), 2):
            a, b = sig_to_drugs[s1], sig_to_drugs[s2]
            union = a | b
            if not union:
                continue
            rows.append({
                "algorithm": alg,
                "disease_id": disease,
                "signature_id_1": s1,
                "source_1": meta[s1]["source"],
                "dataset_id_1": meta[s1]["dataset_id"],
                "contrast_id_1": meta[s1]["contrast_id"],
                "signature_id_2": s2,
                "source_2": meta[s2]["source"],
                "dataset_id_2": meta[s2]["dataset_id"],
                "contrast_id_2": meta[s2]["contrast_id"],
                f"jaccard_top{top_k}": len(a & b) / len(union),
            })
    return pd.DataFrame(rows)


# -----------------------------
# Main scoring loop
# -----------------------------

def add_signature_metadata(score_df: pd.DataFrame, sig_meta: Dict[str, str], algorithm: str) -> pd.DataFrame:
    if score_df.empty:
        return score_df
    score_df = score_df.copy()
    score_df["algorithm"] = algorithm
    for k, v in sig_meta.items():
        score_df[k] = v
    return score_df


def run_all_algorithms(
    disease_df: pd.DataFrame,
    drug_sig: pd.DataFrame,
    drug_targets: pd.DataFrame,
    ppi: pd.DataFrame,
    cfg: PipelineConfig,
) -> pd.DataFrame:
    all_extra_genes = set(disease_df["gene"].unique()) | set(drug_targets["gene"].unique())
    network = build_gene_network(ppi, all_extra_genes)

    score_frames = []
    sig_groups = list(disease_df.groupby("signature_id", sort=False))
    if cfg.max_signatures is not None:
        sig_groups = sig_groups[:cfg.max_signatures]

    logging.info("Running algorithms for %s disease signatures", len(sig_groups))

    for i, (sig_id, sig) in enumerate(sig_groups, start=1):
        first = sig.iloc[0]
        sig_meta = {
            "signature_id": sig_id,
            "source": first["source"],
            "dataset_id": first["dataset_id"],
            "disease_id": first["disease_id"],
            "contrast_id": first["contrast_id"],
        }
        if i % 10 == 0 or i == 1:
            logging.info("[%s/%s] scoring signature: %s", i, len(sig_groups), sig_id)

        selected, up_genes, down_genes = select_signature_genes(sig, cfg)
        sig_for_corr = sig[["gene", "logFC", "FDR", "pvalue"]].copy()
        sig_selected = selected[["gene", "logFC", "FDR", "pvalue"]].copy()

        a1 = reverse_correlation_score(sig_for_corr, drug_sig, cfg)
        score_frames.append(add_signature_metadata(a1, sig_meta, "A1_reverse_correlation"))

        a2 = ks_gsea_reversal_score(up_genes, down_genes, drug_sig, cfg)
        score_frames.append(add_signature_metadata(a2, sig_meta, "A2_KS_GSEA_reversal"))

        a3 = weighted_rges_score(sig_selected, drug_sig, cfg)
        score_frames.append(add_signature_metadata(a3, sig_meta, "A3_weighted_RGES_like"))

        a4 = network_score(sig_selected, drug_targets, network, cfg)
        score_frames.append(add_signature_metadata(a4, sig_meta, "A4_network_propagation"))

    score_frames = [x for x in score_frames if x is not None and not x.empty]
    if not score_frames:
        return pd.DataFrame()

    scores = pd.concat(score_frames, ignore_index=True, sort=False)
    scores = scores.sort_values(["algorithm", "signature_id", "score"], ascending=[True, True, False])
    return scores


def make_top_drug_table(scores: pd.DataFrame, n: int) -> pd.DataFrame:
    if scores.empty:
        return pd.DataFrame()
    return (
        scores.sort_values("score", ascending=False)
              .groupby(["algorithm", "signature_id"], as_index=False, group_keys=False)
              .head(n)
              .copy()
    )


def make_source_algorithm_matrix(eval_summary: pd.DataFrame, primary_metric: str) -> pd.DataFrame:
    if eval_summary.empty or primary_metric not in eval_summary.columns:
        return pd.DataFrame()
    return eval_summary.pivot_table(index="source", columns="algorithm", values=primary_metric, aggfunc="mean").reset_index()


# -----------------------------
# CLI
# -----------------------------

def parse_eval_ks(s: str) -> Tuple[int, ...]:
    return tuple(int(x.strip()) for x in s.split(",") if x.strip())


def parse_args() -> PipelineConfig:
    ap = argparse.ArgumentParser(description="Drug repositioning algorithm evaluation pipeline")
    ap.add_argument("--disease_signatures", required=True, type=Path)
    ap.add_argument("--drug_signatures", required=True, type=Path)
    ap.add_argument("--gold_standard", type=Path, default=None)
    ap.add_argument("--drug_targets", type=Path, default=None)
    ap.add_argument("--ppi_edges", type=Path, default=None)
    ap.add_argument("--out_dir", required=True, type=Path)
    ap.add_argument("--fdr_cutoff", type=float, default=0.05)
    ap.add_argument("--lfc_cutoff", type=float, default=0.25)
    ap.add_argument("--top_n_genes", type=int, default=250)
    ap.add_argument("--min_common_genes", type=int, default=30)
    ap.add_argument("--min_gene_set_size", type=int, default=10)
    ap.add_argument("--eval_ks", type=str, default="10,20,50,100")
    ap.add_argument("--top_output_n", type=int, default=100)
    ap.add_argument("--rwr_restart", type=float, default=0.50)
    ap.add_argument("--rwr_max_iter", type=int, default=100)
    ap.add_argument("--rwr_tol", type=float, default=1e-9)
    ap.add_argument("--max_signatures", type=int, default=None, help="Debug option: only run first N signatures")
    ap.add_argument("--max_drugs", type=int, default=None, help="Debug option: only use first N drugs")
    args = ap.parse_args()

    return PipelineConfig(
        disease_signatures=args.disease_signatures,
        drug_signatures=args.drug_signatures,
        gold_standard=args.gold_standard,
        drug_targets=args.drug_targets,
        ppi_edges=args.ppi_edges,
        out_dir=args.out_dir,
        fdr_cutoff=args.fdr_cutoff,
        lfc_cutoff=args.lfc_cutoff,
        top_n_genes=args.top_n_genes,
        min_common_genes=args.min_common_genes,
        min_gene_set_size=args.min_gene_set_size,
        eval_ks=parse_eval_ks(args.eval_ks),
        top_output_n=args.top_output_n,
        rwr_restart=args.rwr_restart,
        rwr_max_iter=args.rwr_max_iter,
        rwr_tol=args.rwr_tol,
        max_signatures=args.max_signatures,
        max_drugs=args.max_drugs,
    )


def main() -> None:
    cfg = parse_args()
    setup_logger(cfg.out_dir)
    logging.info("Starting drug repositioning pipeline")
    logging.info("Config: %s", cfg)

    disease_df = load_disease_signatures(cfg.disease_signatures)
    drug_sig = load_drug_signatures(cfg.drug_signatures, max_drugs=cfg.max_drugs)
    gold = load_gold_standard(cfg.gold_standard)
    drug_targets = load_drug_targets(cfg.drug_targets)
    ppi = load_ppi_edges(cfg.ppi_edges)

    # Save cleaned inputs for traceability.
    write_tsv(disease_df.head(1000), cfg.out_dir / "preview_cleaned_disease_signatures_first1000.tsv")
    write_tsv(drug_sig.head(1000), cfg.out_dir / "preview_cleaned_drug_signatures_first1000.tsv")

    scores = run_all_algorithms(disease_df, drug_sig, drug_targets, ppi, cfg)
    if scores.empty:
        logging.error("No scores generated. Check gene ID overlap and input files.")
        return

    write_tsv(scores, cfg.out_dir / "scores_all_algorithms.tsv")

    top_drugs = make_top_drug_table(scores, cfg.top_output_n)
    write_tsv(top_drugs, cfg.out_dir / "top_drugs_by_signature.tsv")

    eval_by_sig, eval_summary = evaluate_scores(scores, gold, cfg)
    if not eval_by_sig.empty:
        write_tsv(eval_by_sig, cfg.out_dir / "evaluation_by_signature.tsv")
        write_tsv(eval_summary, cfg.out_dir / "evaluation_summary.tsv")

        primary_metric = "ndcg@50" if "ndcg@50" in eval_summary.columns else f"ndcg@{cfg.eval_ks[min(1, len(cfg.eval_ks)-1)]}"
        matrix = make_source_algorithm_matrix(eval_summary, primary_metric=primary_metric)
        if not matrix.empty:
            write_tsv(matrix, cfg.out_dir / "source_algorithm_matrix.tsv")

    jaccard_k = 50 if 50 in cfg.eval_ks else cfg.eval_ks[-1]
    jaccard = compute_cross_source_jaccard(scores, top_k=jaccard_k)
    if not jaccard.empty:
        write_tsv(jaccard, cfg.out_dir / "cross_source_jaccard.tsv")
        jac_summary = (
            jaccard.groupby(["algorithm", "disease_id"], as_index=False)
                   .mean(numeric_only=True)
        )
        write_tsv(jac_summary, cfg.out_dir / "cross_source_jaccard_summary.tsv")

    logging.info("Pipeline finished successfully")


if __name__ == "__main__":
    main()
