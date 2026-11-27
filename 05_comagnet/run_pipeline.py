"""CoMAG-Net gene extraction and prioritisation, end to end.

Usage:  python run_pipeline.py --results <folder with the archived TCGA BRCA results>
Reads the archived files read-only and writes everything under ./outputs/.
Tiers written to selection_funnel.csv follow the methodology document.

Inputs (from the project's results folder, never modified):
  counts_filtered_224.pkl.gz, paired_sample_manifest.csv      expression (112 pairs)
  BRCA_differential_methylation_all_genes.csv                 methylation (90 pairs)
  BRCA_differential_CNV_all_genes.csv                         CNV (58 pairs)
  BRCA_primary_tumor_protein_altering_mutations.csv,
  complete_four_omics_patients.csv                            mutation (58 / 977 patients)
  data/string_v12_combined700_pool.csv                        STRING 12.0 edges (fetched once, cached)
"""
import argparse, json, os, sys
import numpy as np, pandas as pd
from scipy import stats, special, optimize
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from comagnet.game import Config
from comagnet.network import disease_relevance, load_edges, local_context
from comagnet.rank import run

EPS = 1e-12
THRESHOLDS = {"E": 1.0, "M": 0.1, "C": 0.1}   # |log2FC|, |delta beta|, |log2 copy ratio|
TRUNC = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation"}


# ---------- 1. expression: TMM log-CPM, paired moderated t (limma-equivalent) ----------
def tmm(X, logratio_trim=.3, sum_trim=.05):
    lib = X.sum(0); q75 = np.percentile(X / lib, 75, axis=0); ref = np.argmin(np.abs(q75 - q75.mean()))
    f = np.ones(X.shape[1]); r = X[:, ref]; nR = lib[ref]
    for k in range(X.shape[1]):
        o = X[:, k]; nO = lib[k]
        with np.errstate(divide="ignore", invalid="ignore"):
            lr = np.log2((o / nO) / (r / nR)); ae = (np.log2(o / nO) + np.log2(r / nR)) / 2
            v = (nO - o) / nO / o + (nR - r) / nR / r
        ok = np.isfinite(lr) & np.isfinite(ae); lr, ae, v = lr[ok], ae[ok], v[ok]
        n = len(lr); lo = np.floor(n * logratio_trim) + 1; hi = n + 1 - lo; los = np.floor(n * sum_trim) + 1; his = n + 1 - los
        rl, rs = stats.rankdata(lr), stats.rankdata(ae)
        keep = (rl >= lo) & (rl <= hi) & (rs >= los) & (rs <= his)
        f[k] = 2 ** (np.sum(lr[keep] / v[keep]) / np.sum(1 / v[keep]))
    return f / np.exp(np.mean(np.log(f)))


def fit_f_dist(s2, df1):
    s2 = np.maximum(s2, 1e-5 * np.median(s2)); z = np.log(s2)
    e = z - special.digamma(df1 / 2) + np.log(df1 / 2); emean = e.mean()
    evar = np.var(e, ddof=1) - special.polygamma(1, df1 / 2)
    if evar <= 0:
        return np.exp(emean), np.inf
    d = optimize.brentq(lambda d: special.polygamma(1, d) - evar, 1e-8, 1e8)
    return np.exp(emean + special.digamma(d) - np.log(d)), 2 * d


def expression(R):
    p = pd.read_pickle(f"{R}/counts_filtered_224.pkl.gz"); p.columns = [c[:15] for c in p.columns]
    man = pd.read_csv(f"{R}/paired_sample_manifest.csv")
    tb = [b[:15] for b in man.tumor_barcode]; nb = [b[:15] for b in man.normal_barcode]
    X = p[tb + nb].values.astype(float); lib = X.sum(0) * tmm(X)
    L = np.log2((X + 0.5) / (lib + 1) * 1e6); n = len(tb); Dm = L[:, :n] - L[:, n:]
    lfc = Dm.mean(1); s2 = Dm.var(1, ddof=1); s0, d0 = fit_f_dist(s2, n - 1)
    post = (d0 * s0 + (n - 1) * s2) / (d0 + n - 1); t = lfc / np.sqrt(post / n)
    pv = 2 * stats.t.sf(np.abs(t), n - 1 + d0); q = multipletests(pv, method="fdr_bh")[1]
    df = pd.DataFrame({"gene_id": [g.split("|")[0] for g in p.index], "effect": lfc, "q": q, "n": n})
    return df[df.gene_id != "?"].sort_values("q").drop_duplicates("gene_id")


# ---------- 2. mutation: 58 matched patients, 20/20 rule on 977 patients ----------
def mutation(R, universe):
    mut = pd.read_csv(f"{R}/BRCA_primary_tumor_protein_altering_mutations.csv", low_memory=False)
    pts = set(pd.read_csv(f"{R}/complete_four_omics_patients.csv").patient_id)
    mis = mut[mut.Variant_Classification == "Missense_Mutation"]
    hot = mis.groupby(["Hugo_Symbol", "amino_acid_change_WU"]).Patient_ID.nunique()
    hotset = set(hot[hot >= 3].index)
    mut["trunc"] = mut.Variant_Classification.isin(TRUNC)
    mut["hot"] = [(g, a) in hotset for g, a in zip(mut.Hugo_Symbol, mut.amino_acid_change_WU)]
    gg = mut.groupby("Hugo_Symbol").agg(n=("trunc", "size"), tr=("trunc", "mean"), hs=("hot", "mean"))
    gg = gg[gg.n >= 10]
    cls = pd.Series(np.where(gg.tr > .20, "TSG", np.where((gg.hs > .20) & (gg.tr < .05), "OG", "unclassified")), gg.index)
    m58 = mut[mut.Patient_ID.isin(pts)].copy(); m58["gclass"] = m58.Hugo_Symbol.map(cls).fillna("unclassified")

    def direction(d):
        c = d.gclass.iloc[0]
        if c == "OG" and d.hot.any(): return 1
        if c == "TSG" and (d.trunc.any() or d.hot.any()): return -1
        if d.trunc.all(): return -1
        return 0
    dirs = m58.groupby("Hugo_Symbol").apply(direction, include_groups=False)
    nm = m58.groupby("Hugo_Symbol").Patient_ID.nunique()
    u = pd.DataFrame({"gene_id": sorted(set(universe) | set(mut.Hugo_Symbol))})
    u["n_mut"] = u.gene_id.map(nm).fillna(0); u["n"] = len(pts); u["effect"] = u.n_mut / u.n
    u["direction"] = u.gene_id.map(dirs).fillna(0).astype(int)
    return u


def pct(x):
    r = stats.rankdata(x, method="average"); return (r - 1) / (len(x) - 1)


def build_evidence(R):
    e = expression(R)
    m = pd.read_csv(f"{R}/BRCA_differential_methylation_all_genes.csv").rename(columns={"Gene_Symbol": "gene_id", "logFC": "effect", "adj.P.Val": "q"}); m["n"] = 90
    c = pd.read_csv(f"{R}/BRCA_differential_CNV_all_genes.csv").dropna(subset=["Gene_Symbol"]).sort_values("adj.P.Val").drop_duplicates("Gene_Symbol")
    c = c.rename(columns={"Gene_Symbol": "gene_id", "logFC": "effect", "adj.P.Val": "q"}); c["n"] = 58
    rows = []
    for mod, d in (("E", e), ("M", m), ("C", c)):
        d = d[["gene_id", "effect", "q", "n"]].copy(); d["modality"] = mod; d["measured"] = 1
        d["score"] = (pct(d.effect.abs().values) + pct(-np.log10(np.maximum(d.q.values, EPS)))) / 2
        d["direction"] = 0 if mod == "M" else np.sign(d.effect).astype(int)   # no promoter annotation for M
        d["passes_threshold"] = (d.q < .05) & (d.effect.abs() >= THRESHOLDS[mod])
        d["eligible"] = d.passes_threshold & (d.direction != 0); rows.append(d)
    u = mutation(R, e.gene_id)
    sc = pct(u.effect.values); sc[u.effect.values == 0] = 0
    u = u.assign(modality="U", measured=1, q=np.nan, score=sc, passes_threshold=u.n_mut > 0)
    u["eligible"] = u.passes_threshold & (u.direction != 0); rows.append(u)
    cols = ["gene_id", "modality", "measured", "effect", "q", "n", "score", "direction", "passes_threshold", "eligible"]
    ev = pd.concat([r[cols] for r in rows]).sort_values(["gene_id", "modality"]).reset_index(drop=True)
    ev["source"] = ev.modality.map({"E": "recomputed paired expression", "M": "archived methylation limma",
                                    "C": "archived CNV limma", "U": "TCGA MAF, 58 patients"})
    return ev


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--results", required=True)
    ap.add_argument("--edges", default="data/string_v12_combined700_pool.csv"); ap.add_argument("--out", default="outputs")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    ev = build_evidence(a.results); ev.to_csv(f"{a.out}/evidence_long.csv", index=False)
    D = disease_relevance(ev); H = local_context(load_edges(a.edges, .7, True), D)
    cfg = Config(); G = run(ev, D, H, cfg); G.to_csv(f"{a.out}/genes.csv", index=False)
    coal = np.where(G.direction == "inhibition", G.coalition_I, np.where(G.direction == "restoration", G.coalition_R, ""))
    size = pd.Series(coal).str.split("+").apply(lambda x: len([y for y in x if y])).values
    final = G[(size >= 2) & G.direction.isin(["inhibition", "restoration"]).values]
    final.to_csv(f"{a.out}/final_candidates.csv", index=False)
    json.dump({"config": vars(cfg) | {"compatible": [sorted(s) for s in cfg.compatible]},
               "thresholds": THRESHOLDS, "n_universe": int(ev.gene_id.nunique()), "n_final": int(len(final))},
              open(f"{a.out}/run_parameters.json", "w"), indent=1)
    print(f"universe {ev.gene_id.nunique()} genes, final {len(final)}")


if __name__ == "__main__":
    main()
