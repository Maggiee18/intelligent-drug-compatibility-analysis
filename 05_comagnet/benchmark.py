"""Benchmark CoMAG-Net against baseline gene prioritisation methods (mentor Steps 8 and 9).

Same gene universe (every measured gene), same labels and same metrics for every method.

Labels
  Known breast cancer targets: genes that are the mechanism-of-action target of a drug with
  maximum clinical stage Phase 3 or approval for breast cancer (MONDO_0007254) in the Open
  Targets Platform (sensitivity: Phase 2 or later). Unlabelled genes are not confirmed
  negatives, so AUROC/AUPRC measure enrichment of known targets, not accuracy.
  Functional dependency: DepMap median Chronos for the genes that have it; Spearman with -Chronos.

Metrics: AUROC (Mann-Whitney, ties counted half), AUPRC (average precision over distinct score
thresholds, as scikit-learn), P@50 and NDCG@50 (binary relevance, ties broken by gene name),
Spearman rho. Paired bootstrap over genes (2,000 resamples, seed 11) gives 95% CIs and the
two-sided bootstrap p value of each method's difference from CoMAG-Net.
"""
import numpy as np, pandas as pd
from scipy import stats
from comagnet.game import Config, coalition_value

MODS = list("EMCU")


def layer_matrix(ev):
    S = ev.pivot_table(index="gene_id", columns="modality", values="score").reindex(columns=MODS)
    P = ev.assign(pI=ev.score * (ev.eligible & (ev.direction == 1)), pR=ev.score * (ev.eligible & (ev.direction == -1)))
    PI = P.pivot_table(index="gene_id", columns="modality", values="pI", fill_value=0).reindex(columns=MODS, fill_value=0)
    PR = P.pivot_table(index="gene_id", columns="modality", values="pR", fill_value=0).reindex(columns=MODS, fill_value=0)
    return S, PI, PR


# ---------------- methods ----------------
def ewra(S):
    """Equal-weighted rank aggregation: mean of per-layer rank percentiles over measured layers."""
    R = S.rank(pct=True)          # percentile of each gene's evidence within its layer
    return R.mean(axis=1, skipna=True)


def rra(S):
    """Robust Rank Aggregation (Kolde et al. 2012): rho = min_k Beta(k, n-k+1) CDF of the
    k-th smallest normalised rank, Bonferroni corrected by the number of ranked lists n.
    Score = -log10(rho). Genes are ranked within each layer by evidence (best rank -> 0)."""
    R = (S.rank(ascending=False) / S.notna().sum()).values      # normalised ranks in (0, 1]
    out = np.full(len(S), np.nan)
    for i, row in enumerate(R):
        r = np.sort(row[~np.isnan(row)]); n = len(r)
        if n == 0: continue
        k = np.arange(1, n + 1)
        p = stats.beta.cdf(r, k, n - k + 1)
        out[i] = min(1.0, p.min() * n)
    return pd.Series(-np.log10(np.maximum(out, 1e-300)), index=S.index)


def topsis(S, w=None):
    """TOPSIS with equal weights; criteria = four layer scores, benefit type; an unmeasured
    layer contributes no evidence (0)."""
    X = S.fillna(0.0).values
    w = np.full(X.shape[1], 1 / X.shape[1]) if w is None else np.asarray(w)
    V = X / np.sqrt((X ** 2).sum(0)) * w
    best, worst = V.max(0), V.min(0)
    dp = np.sqrt(((V - best) ** 2).sum(1)); dm = np.sqrt(((V - worst) ** 2).sum(1))
    return pd.Series(dm / (dp + dm), index=S.index)


def pns(D, H, alpha=0.5):
    """PPI-based neighbourhood scoring: a gene's own disease relevance blended with the
    weighted mean relevance of its STRING neighbours."""
    return (1 - alpha) * D + alpha * H.reindex(D.index).fillna(0.0)


def scg(PI, PR, H, cfg=Config()):
    """Static cooperative game: Eq. 8 with every eligible agent, no subset selection."""
    out = {}
    Hd = H.to_dict(); a = PI.to_dict("index"); b = PR.to_dict("index")
    for g in PI.index:
        best = 0.0
        for p, n in ((a[g], b[g]), (b[g], a[g])):
            S = tuple(m for m in MODS if p[m] > 0)
            best = max(best, coalition_value(S, p, sum(n.values()) / 4, Hd.get(g, 0.0), cfg))
        out[g] = best
    return pd.Series(out)


def direction_aware_sum(PI, PR):
    return pd.concat([PI.sum(axis=1) - PR.sum(axis=1), PR.sum(axis=1) - PI.sum(axis=1)], axis=1).max(axis=1)


# ---------------- metrics ----------------
def auroc(s, y):
    pos = s[y == 1]; neg = s[y == 0]
    if len(pos) == 0 or len(neg) == 0: return np.nan
    r = stats.rankdata(np.concatenate([pos, neg]))
    return (r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def auprc(s, y):
    o = np.argsort(-s, kind="mergesort"); s, y = s[o], y[o]
    tp = np.cumsum(y); fp = np.cumsum(1 - y)
    last = np.r_[np.diff(s) != 0, True]           # one point per distinct threshold
    tp, fp = tp[last], fp[last]
    prec = tp / (tp + fp); rec = tp / y.sum()
    return np.sum(np.diff(np.r_[0, rec]) * prec)


def at_k(s, y, names, k=50):
    o = np.lexsort((names, -s))[:k]; rel = y[o]
    p = rel.mean()
    dcg = np.sum(rel / np.log2(np.arange(2, k + 2)))
    ideal = np.sum(1 / np.log2(np.arange(2, min(k, y.sum()) + 2)))
    return p, dcg / ideal


def all_metrics(s, y, names, dep_idx, dep_vals):
    p50, n50 = at_k(s, y, names)
    rho = stats.spearmanr(s[dep_idx], -dep_vals)[0]
    return np.array([auroc(s, y), auprc(s, y), p50, n50, rho])


def bootstrap(scores, y, names, dep_idx, dep_vals, ref, B=2000, seed=11):
    rng = np.random.default_rng(seed); n = len(y); m = len(dep_idx)
    res = {k: [] for k in scores}
    for _ in range(B):
        i = rng.integers(0, n, n); j = rng.integers(0, m, m)
        for k, s in scores.items():
            si = s[i]; yi = y[i]
            p50, n50 = at_k(si, yi, names[i])
            res[k].append([auroc(si, yi), auprc(si, yi), p50, n50,
                           stats.spearmanr(s[dep_idx[j]], -dep_vals[j])[0]])
    res = {k: np.array(v) for k, v in res.items()}
    ci = {k: np.nanpercentile(v, [2.5, 97.5], axis=0) for k, v in res.items()}
    pv = {}
    for k, v in res.items():
        d = v - res[ref]
        pv[k] = np.minimum(1, 2 * np.minimum((d <= 0).mean(0), (d >= 0).mean(0)))
    return ci, pv
