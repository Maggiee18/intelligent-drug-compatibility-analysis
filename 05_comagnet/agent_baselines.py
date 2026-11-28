"""Agent based baselines for gene prioritisation, run on the same evidence table and gene
universe as CoMAG-Net. Each omics layer is an agent that sees only its own evidence.

A1 Multi-agent majority vote   each agent votes for its top 5 % of measured genes; score = votes
                               plus the mean of available agent scores / 10 (tie breaker)
A2 Multi-agent Borda count     each agent awards 1 - normalised rank to every gene it measured
                               (Borda 1781 / de Borda social choice); points summed over agents
A3 Trust-weighted consensus    agents learn their weights from agreement with their peers by
                               repeated averaging (DeGroot 1974 style), then a weighted mean of
                               the layers each gene has
A4 Communicating agents        expression agent reports the phenotype; CNV sends a dosage message
                               when it moves with expression, methylation a silencing message when
                               it moves against it; expression rescores with what it heard
A5 Network agent consensus     every gene is an agent holding a belief (its disease relevance D);
                               agents repeatedly average with STRING neighbours while keeping part
                               of their own evidence (DeGroot consensus with stubbornness 0.5)
"""
import numpy as np, pandas as pd
from scipy import stats

MODS = list("EMCU")


def _scores(ev):
    return ev.pivot_table(index="gene_id", columns="modality", values="score").reindex(columns=MODS)


def majority_vote(ev, top=0.05):
    S = _scores(ev)
    votes = sum((S[m] >= S[m].quantile(1 - top)).astype(int) for m in MODS)
    return votes + S.mean(axis=1) / 10


def borda(ev):
    S = _scores(ev)
    pts = 1 - (S.rank(ascending=False) - 1).div(S.notna().sum() - 1)
    return pts.fillna(0).sum(axis=1)


def trust_weighted(ev, iters=200, tol=1e-6):
    S = _scores(ev); w = np.full(4, 0.25); X = S.values
    for _ in range(iters):
        new = []
        for i in range(4):
            o = [j for j in range(4) if j != i]
            Wo = np.where(np.isnan(X[:, o]), 0, w[o]); peer = np.nansum(np.nan_to_num(X[:, o]) * Wo, 1) / np.maximum(Wo.sum(1), 1e-12)
            ok = ~np.isnan(X[:, i]) & (Wo.sum(1) > 0)
            new.append(max(stats.spearmanr(X[ok, i], peer[ok])[0], 0.01))
        new = 0.5 * w + 0.5 * np.array(new) / sum(new)
        if np.abs(new - w).max() < tol:
            w = new; break
        w = new
    Wm = np.where(np.isnan(X), 0, w)
    return pd.Series(np.nansum(np.nan_to_num(X) * Wm, 1) / np.maximum(Wm.sum(1), 1e-12), index=S.index), dict(zip(MODS, w.round(3)))


def communicating(ev):
    S = _scores(ev)
    sgn = ev.pivot_table(index="gene_id", columns="modality", values="effect").reindex(columns=MODS).apply(np.sign)
    sig = ev.pivot_table(index="gene_id", columns="modality", values="passes_threshold", aggfunc="max").reindex(columns=MODS)
    ex = sgn["E"]
    msg_c = np.where((sgn["C"] == ex) & ex.notna(), S["C"].fillna(0), 0.0)
    msg_m = np.where((sgn["M"] == -ex) & ex.notna(), S["M"].fillna(0), 0.0)
    out = S["E"].fillna(0) * (1 + msg_c + msg_m) / 3 + 0.1 * S["U"].fillna(0)
    return out


def network_consensus(D, edges, stubborn=0.5, iters=50):
    genes = D.index; idx = {g: i for i, g in enumerate(genes)}
    e = edges[edges.gene_a.isin(idx) & edges.gene_b.isin(idx)]
    a = e.gene_a.map(idx).values; b = e.gene_b.map(idx).values; w = e.combined_score.values
    x0 = D.values.astype(float); x = x0.copy()
    deg = np.bincount(a, w, len(genes)) + np.bincount(b, w, len(genes))
    for _ in range(iters):
        nb = np.bincount(a, w * x[b], len(genes)) + np.bincount(b, w * x[a], len(genes))
        mean_nb = np.where(deg > 0, nb / np.maximum(deg, 1e-12), x)
        x = stubborn * x0 + (1 - stubborn) * mean_nb
    return pd.Series(x, index=genes)
