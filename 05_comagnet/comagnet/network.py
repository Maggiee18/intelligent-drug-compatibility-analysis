"""PPI context (Step 3.2). H is computed once from measured evidence and never
propagated; edges carry no sign and cannot nominate a gene on their own."""
import pandas as pd


def disease_relevance(evidence: pd.DataFrame) -> pd.Series:
    """D(g) = sum_i e_i(g) / 4 over measured layers (Eq. 6); denominator stays 4."""
    e = evidence[evidence.measured == 1].groupby("gene_id").score.sum()
    return e / 4.0


def load_edges(path, min_score=0.7, require_experimental=True):
    ed = pd.read_csv(path)
    ed = ed[ed.combined_score >= min_score]
    if require_experimental:
        ed = ed[ed.escore > 0]
    ed = ed[ed.gene_a != ed.gene_b].drop_duplicates(["gene_a", "gene_b"])
    return ed


def local_context(edges: pd.DataFrame, D: pd.Series) -> pd.Series:
    """H(g) = sum_j w(g,j) D(j) / sum_j w(g,j), measured neighbours only (Eq. 7); 0 if none."""
    both = pd.concat([
        edges.rename(columns={"gene_a": "g", "gene_b": "j"}),
        edges.rename(columns={"gene_b": "g", "gene_a": "j"}),
    ])
    both = both[both.j.isin(D.index)]
    both["wD"] = both.combined_score * both.j.map(D)
    agg = both.groupby("g")[["wD", "combined_score"]].sum()
    H = (agg.wD / agg.combined_score).reindex(D.index).fillna(0.0)
    return H
