"""Hypothesis scores, directional confidence and export (Step 5.1, Eqs. 12-13)."""
import pandas as pd
from .agents import build_agents, mailbox
from .game import Config, best_coalition
from .explain import shapley

EPS = 1e-12
HYP = {"I": 1, "R": -1}


def run(evidence: pd.DataFrame, D: pd.Series, H: pd.Series, cfg: Config = Config(),
        genes=None, cdir_threshold=0.2):
    agents = build_agents(evidence)
    genes = sorted(evidence.gene_id.unique()) if genes is None else genes
    rows = []
    for g in genes:
        msgs = mailbox(agents, g)
        Hg = float(H.get(g, 0.0))
        rec = {"gene": g, "D": float(D.get(g, 0.0)), "H": Hg,
               "coverage": sum(m.measured for m in msgs),
               "layers_measured": "".join(m.modality for m in msgs if m.measured)}
        for hname, h in HYP.items():
            p, n = {}, {}
            for a in agents:
                p[a.modality], n[a.modality] = a.nominate(g, h)
            S, v, F, marg = best_coalition(p, n, Hg, cfg)
            for a in agents:
                a.accept(g, h, S)
            phi = shapley(S, p, F, Hg, cfg) if S else {}
            rec[f"T_{hname}"] = v
            rec[f"coalition_{hname}"] = "+".join(S)
            rec[f"opposing_{hname}"] = "+".join(k for k, x in n.items() if x > 0)
            rec[f"F_{hname}"] = F
            for m in ("E", "M", "C", "U"):
                rec[f"phi_{hname}_{m}"] = phi.get(m, 0.0)
        TI, TR = rec["T_I"], rec["T_R"]
        rec["T"] = max(TI, TR)
        rec["C_dir"] = abs(TI - TR) / (TI + TR + EPS)
        if TI == 0 and TR == 0:
            rec["direction"] = "not nominated"
        elif rec["C_dir"] < cdir_threshold:
            rec["direction"] = "ambiguous"
        else:
            rec["direction"] = "inhibition" if TI > TR else "restoration"
        rows.append(rec)
    out = pd.DataFrame(rows).sort_values(["T", "gene"], ascending=[False, True]).reset_index(drop=True)
    out["rank"] = range(1, len(out) + 1)
    return out
