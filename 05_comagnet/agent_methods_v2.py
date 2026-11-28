"""Three further agent methods, as fixed in benchmark/PROTOCOL_agent_methods_v2.md."""
from itertools import combinations
import math
import numpy as np, pandas as pd
from scipy import stats

SM_STRICT = ["High-Quality Pocket", "Med-Quality Pocket", "Druggable Family"]
AB_STRICT = ["UniProt loc high conf", "GO CC high conf", "UniProt loc med conf",
             "UniProt SigP or TMHMM", "GO CC med conf", "Human Protein Atlas loc"]
SM_LIGAND = ["Structure with Ligand", "High-Quality Ligand"]
CLINICAL = {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical"}


# ---------- Method 1: druggability agent ----------
def druggability_score(tract, ligand=False):
    t = tract[~tract.label.isin(CLINICAL)]
    keep = (t.modality == "SM") & t.label.isin(SM_STRICT + (SM_LIGAND if ligand else [])) | \
           (t.modality == "AB") & t.label.isin(AB_STRICT)
    frac = t[keep].groupby("gene_id").value.mean()
    r = stats.rankdata(frac.values, method="average")
    return pd.Series((r - 1) / (len(r) - 1), index=frac.index)


PLAYERS = ("E", "M", "C", "U", "Dg")
COMPATIBLE = {frozenset({"E", "C"}), frozenset({"E", "Dg"}), frozenset({"C", "Dg"})}


def value5(S, p, F, H, tau=.25, beta=.30, delta=.50, mu=.15, n=5):
    if not S:
        return 0.0
    v = sum(p[i] - tau for i in S) / n
    v += beta * sum(math.sqrt(p[i] * p[j]) for i, j in combinations(S, 2) if frozenset({i, j}) in COMPATIBLE) / (n * (n - 1) / 2)
    v -= delta * len(S) * F / n
    v += mu * len(S) * H / n
    return v


def comag_with_druggability(PI, PR, H, Dg):
    """CoMAG-Net game with a fifth, inhibition only druggability agent; exact search of 32 subsets."""
    out, coal = {}, {}
    a = PI.to_dict("index"); b = PR.to_dict("index"); Hd = H.to_dict(); Dd = Dg.to_dict()
    for g in PI.index:
        best, bestS = 0.0, ()
        for h, (p0, n0) in (("I", (a[g], b[g])), ("R", (b[g], a[g]))):
            p = dict(p0); p["Dg"] = Dd.get(g, 0.0) if h == "I" else 0.0
            n = dict(n0); n["Dg"] = 0.0
            F = sum(n.values()) / 5
            elig = [x for x in PLAYERS if p.get(x, 0) > 0]
            omics = [x for x in elig if x != "Dg"]
            if not omics:          # druggability alone cannot nominate a gene
                continue
            for r in range(1, len(elig) + 1):
                for S in combinations(elig, r):
                    if not any(x != "Dg" for x in S):
                        continue
                    v = value5(S, p, F, Hd.get(g, 0.0))
                    if v > best + 1e-12:
                        best, bestS = v, (h,) + S
        out[g] = best; coal[g] = "+".join(bestS[1:]) if bestS else ""
    return pd.Series(out), pd.Series(coal)


# ---------- Method 2: coordinator agent ----------
def coordinator_oof(X, y, seed=11, folds=5):
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.model_selection import StratifiedKFold
    oof = np.zeros(len(y)); coefs = []
    for tr, te in StratifiedKFold(folds, shuffle=True, random_state=seed).split(X, y):
        mdl = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000))
        mdl.fit(X[tr], y[tr]); oof[te] = mdl.predict_proba(X[te])[:, 1]
        coefs.append(mdl[-1].coef_[0])
    return oof, np.mean(coefs, 0)


# ---------- Method 3: degree corrected network agents ----------
def degree_corrected(score, edges, bins=20):
    deg = pd.concat([edges.gene_a, edges.gene_b]).value_counts().reindex(score.index).fillna(0)
    z = pd.Series(0.0, index=score.index)
    conn = deg > 0
    q = pd.qcut(deg[conn].rank(method="first"), bins, labels=False)
    groups = pd.concat([q, pd.Series(-1, index=deg[~conn].index)])
    for _, idx in groups.groupby(groups).groups.items():
        s = score[idx]; sd = s.std()
        z[idx] = (s - s.mean()) / sd if sd > 0 else 0.0
    return z
