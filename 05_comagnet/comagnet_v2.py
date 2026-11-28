"""CoMAG-Net v2: omics agents + druggability agent + tumour expression agent, combined by a
coordinator agent that learns how much to trust each message (benchmark/PROTOCOL_comagnet_v2.md).

Messages per gene: E, M, C, U scores; inhibition and restoration support; the v1 game outputs
T_I, T_R and C_dir; network context H; disease relevance D; druggability; tumour expression.
Coordinator: L2 logistic regression (C = 1, balanced classes, standardised), scored only out of
fold with 5 fold stratified cross validation repeated 5 times (seeds 11 to 15).
"""
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import StratifiedKFold

import benchmark as B
import agent_methods_v2 as V
from comagnet.network import disease_relevance, load_edges, local_context

MESSAGES = ["E", "M", "C", "U", "support_I", "support_R", "T_I", "T_R", "C_dir", "H", "D",
            "druggability", "tumour_expression"]


def build_messages(ev, genes_csv, edges_csv, tract_csv, expression_csv):
    G = pd.read_csv(genes_csv).set_index("gene"); genes = G.index
    edges = load_edges(edges_csv, .7, True)
    D = disease_relevance(ev); H = local_context(edges, D); S, PI, PR = B.layer_matrix(ev)
    Dg = V.druggability_score(pd.read_csv(tract_csv))
    ex = pd.read_csv(expression_csv).set_index("symbol").AveExpr.rank(pct=True)
    r = lambda s: s.reindex(genes).fillna(0).astype(float)
    return pd.DataFrame({"E": r(S["E"]), "M": r(S["M"]), "C": r(S["C"]), "U": r(S["U"]),
                         "support_I": r(PI.sum(axis=1)), "support_R": r(PR.sum(axis=1)),
                         "T_I": G.T_I, "T_R": G.T_R, "C_dir": G.C_dir, "H": r(H), "D": r(D),
                         "druggability": r(Dg), "tumour_expression": r(ex)}, index=genes)


def coordinator_cv(F, y, cols=MESSAGES, seeds=(11, 12, 13, 14, 15), folds=5):
    X = F[cols].values; pred = np.zeros(len(y)); coefs = []
    for sd in seeds:
        oof = np.zeros(len(y))
        for tr, te in StratifiedKFold(folds, shuffle=True, random_state=sd).split(X, y):
            m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, class_weight="balanced", max_iter=3000))
            m.fit(X[tr], y[tr]); oof[te] = m.predict_proba(X[te])[:, 1]; coefs.append(m[-1].coef_[0])
        pred += oof / len(seeds)
    return pd.Series(pred, index=F.index), pd.Series(np.mean(coefs, 0), index=cols)
