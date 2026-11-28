"""Time split validation of CoMAG-Net (see PROTOCOL_timesplit.md)."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "../05_comagnet")
import benchmark as B, agent_baselines as AB, comagnet_v2 as C2
from comagnet.network import disease_relevance, load_edges, local_context
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

C = "../05_comagnet/"
ev = pd.read_csv(C + "evidence_long.csv")
F = C2.build_messages(ev, C + "genes.csv", C + "data/string_v12_combined700_pool.csv",
                      "../05_comagnet/benchmark/open_targets_tractability.csv", C + "data/expression.csv")
U = F.index
E = load_edges(C + "data/string_v12_combined700_pool.csv")
deg = pd.concat([E.iloc[:, 0], E.iloc[:, 1]]).value_counts().reindex(U).fillna(0)
cov = ev.groupby("gene_id").modality.nunique().reindex(U).fillna(0)
from scipy import stats
_d = deg.values; deg_bin = np.full(len(_d), -1); _c = _d > 0
deg_bin[_c] = pd.qcut(stats.rankdata(_d[_c], method="ordinal"), 10, labels=False)
deg_bin = pd.Series(deg_bin, index=U)

def strat_auroc(s, y, strata):
    num = den = 0.0
    for c in np.unique(strata):
        k = strata == c
        if 0 < y[k].sum() < k.sum():
            num += B.auroc(s[k], y[k]) * y[k].sum(); den += y[k].sum()
    return num / den

def metrics(s, y, cv, dg):
    return np.array([B.auroc(s, y), strat_auroc(s, y, cv), strat_auroc(s, y, dg), average_precision_score(y, s)])

# sanity check: reproduce published v2 numbers with the full label set
lab = pd.read_csv("../05_comagnet/benchmark/open_targets_breast_cancer_drug_targets.csv")
allpos = set(lab[lab.stage_breast_cancer.isin(["PHASE_3", "APPROVAL", "PHASE_2_3"])].target_symbol)
oof = pd.read_csv("../05_comagnet/benchmark/comagnet_v2_oof_predictions.csv", index_col=0).iloc[:, 0].reindex(U).fillna(0).values
yall = U.isin(allpos).astype(int)
print("check full labels:", metrics(oof, yall, cov.values, deg_bin.values).round(3))

T = pd.read_csv("target_time_split.csv").set_index("target")
old = set(T.index[T.split == "old"]); new = set(T.index[T.split == "new"]); exc = set(T.index[T.split == "excluded"])
y_train = U.isin(old).astype(int)

def fit_score(cols):
    m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, class_weight="balanced", max_iter=3000))
    m.fit(F[cols].values, y_train)
    return m.predict_proba(F[cols].values)[:, 1]

omics_cols = [c for c in C2.MESSAGES if c not in ("druggability", "tumour_expression")]
S = pd.DataFrame(index=U)
S["CoMAG-Net (trained on pre-2016 targets)"] = fit_score(C2.MESSAGES)
S["Omics agents only (same training)"] = fit_score(omics_cols)
S["Druggability agent alone"] = F["druggability"].values
G = pd.read_csv(C + "genes.csv").set_index("gene")
S["Stage 1 coalition game only"] = G["T"].reindex(U).fillna(0).values
St, PI, PR = B.layer_matrix(ev)
D = disease_relevance(ev); H = local_context(E, D)
S["PNS"] = B.pns(D, H).reindex(U).fillna(0).values
S["TOPSIS"] = B.topsis(St).reindex(U).fillna(0).values
S["Borda count"] = AB.borda(ev).reindex(U).fillna(0).values
S["Control: network degree"] = deg.values
S["Control: number of layers measured"] = cov.values

keep = ~U.isin(old | exc)
y = U[keep].isin(new).astype(int)
print("evaluation genes", keep.sum(), "new targets in universe", y.sum())
cvk, dgk = cov.values[keep], deg_bin.values[keep]
res = {m: metrics(S[m].values[keep], y, cvk, dgk) for m in S.columns}

rng = np.random.default_rng(11); n = keep.sum(); B_ = 1000
ref = S.columns[0]; boots = {m: [] for m in S.columns}
for b in range(B_):
    i = rng.integers(0, n, n)
    if y[i].sum() == 0: continue
    for m in S.columns:
        boots[m].append(metrics(S[m].values[keep][i], y[i], cvk[i], dgk[i]))
rows = []
for m in S.columns:
    a = np.array(boots[m]); r = np.array(boots[ref])
    lo, hi = np.percentile(a, [2.5, 97.5], axis=0)
    d = r - a
    p = np.minimum(1, 2 * np.minimum((d <= 0).mean(0), (d >= 0).mean(0))) if m != ref else np.ones(4)
    rows.append(dict(method=m, AUROC=res[m][0], AUROC_lo=lo[0], AUROC_hi=hi[0], AUROC_p_vs_CoMAG=p[0],
                     coverage_AUROC=res[m][1], coverage_lo=lo[1], coverage_hi=hi[1], coverage_p=p[1],
                     degree_AUROC=res[m][2], degree_lo=lo[2], degree_hi=hi[2], degree_p=p[2],
                     AP=res[m][3], AP_lo=lo[3], AP_hi=hi[3], AP_p=p[3]))
out = pd.DataFrame(rows); out.to_csv("timesplit_results.csv", index=False)
print(out[["method", "AUROC", "AUROC_lo", "AUROC_hi", "AUROC_p_vs_CoMAG", "coverage_AUROC", "degree_AUROC", "AP", "AP_p"]].round(3).to_string())

# ranks of new targets under CoMAG-Net among evaluation genes
s = pd.Series(S[ref].values[keep], index=U[keep]).rank(ascending=False)
nr = s[s.index.isin(new)].sort_values()
pd.DataFrame({"target": nr.index, "rank_among_eval_genes": nr.values.astype(int), "of": n,
              "first_phase3": [T.loc[t, "first_date"] for t in nr.index]}).to_csv("new_target_ranks.csv", index=False)
print(nr.astype(int).to_string())
S.to_csv("timesplit_scores.csv")
