"""Figures for the Scientific Reports manuscript (all panels drawn from project result files)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch
import numpy as np, pandas as pd

R = ".."
OUT = "figs/"
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.linewidth": 0.7, "xtick.major.width": 0.7,
                     "ytick.major.width": 0.7, "legend.frameon": False, "savefig.dpi": 600})
INK, MID, GREY, LIGHT = "#1f2933", "#52606d", "#9aa5b1", "#d9dee3"
FOC, BLUE, TEAL, GOLD = "#c2185b", "#1f6fb2", "#2a9d8f", "#d99a00"
SINGLE, DOUBLE = 3.39, 7.01   # 86 mm and 178 mm


def save(fig, name):
    fig.savefig(OUT + name, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def letter(ax, s, x=-0.14, y=1.04):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


# ---------------- Figure 1: architecture ----------------
fig, ax = plt.subplots(figsize=(DOUBLE, 3.0))
ax.set_xlim(0, 100); ax.set_ylim(0, 46); ax.axis("off")


def box(x0, y0, w, h, text, ec=INK, fc="white", bold=False, fs=7.5):
    ax.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0.3,rounding_size=0.8",
                                ec=ec, fc=fc, lw=0.9))
    ax.text(x0 + w / 2, y0 + h / 2, text, ha="center", va="center", fontsize=fs,
            fontweight="bold" if bold else "normal", color=INK, linespacing=1.25)


def arrow(p, q, color=MID):
    ax.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="-|>", color=color, lw=0.9,
                                                     shrinkA=0, shrinkB=0, mutation_scale=8))


ax.text(10, 43.5, "Omics agents", ha="center", fontsize=7.5, color=MID)
for y, t_ in zip([35, 27.5, 20, 12.5], ["Expression\n112 pairs", "Methylation\n90 pairs",
                                         "Copy number\n58 pairs", "Mutation\n58 patients"]):
    box(1.5, y, 17, 5.5, t_)
    arrow((19.1, y + 2.75), (25.7, y + 2.75))
box(26, 11.5, 23, 30, "Stage 1\nDirection aware\ncoalition game\n\ninhibit or restore\nexact Shapley values", ec=BLUE, fc="#eaf2fb")
box(24.5, 1.5, 26, 6.5, "Network context agent\nSTRING, fixed, cannot nominate", ec=MID, fc="#f3f5f7", fs=7)
arrow((37.5, 8.3), (37.5, 11.2))
box(57, 37, 16.5, 6, "Druggability agent\nno clinical fields", ec=FOC, fc="#fbe9f0", fs=7)
box(76, 37, 16.5, 6, "Tumour expression\nagent", ec=FOC, fc="#fbe9f0", fs=7)
box(60, 11.5, 21, 20, "Stage 2\nCoordinator agent\n\nlearns trust in\neach message\n\ncross fitted\n5 folds x 5 seeds", ec=FOC, fc="#fbe9f0")
arrow((65.5, 36.7), (65.5, 31.8)); ax.plot([84.25, 84.25, 76], [36.7, 34, 34], color=MID, lw=0.9)
arrow((76, 34), (76, 31.8))
arrow((49.3, 21.5), (59.7, 21.5))
ax.text(54.5, 22.4, "scores and\nmessages", ha="center", va="bottom", fontsize=6.3, color=MID)
ax.plot([50.8, 70.5], [4.75, 4.75], color=MID, lw=0.9); arrow((70.5, 4.75), (70.5, 11.2))
box(86, 16, 13.3, 11, "Ranked\ngenes with\ndirection and\nexplanation", fs=7)
arrow((81.3, 21.5), (85.7, 21.5))
save(fig, "Figure1.png")

# ---------------- Figure 2: funnel ----------------
rows = [("Measured in at least 1 layer", 31036, INK), ("Expression", 14073, GREY), ("Methylation", 4290, GREY),
        ("Copy number", 27882, GREY), ("Mutation", 18918, GREY), ("Measured in at least 2 layers", 18594, GREY),
        ("Measured in all 4 layers", 2334, GREY), ("Significant in at least 1 layer", 11668, INK),
        ("At least 1 eligible agent (nominated)", 9685, INK), ("Direction unambiguous", 9424, INK),
        ("Selected: at least 2 agreeing layers", 503, FOC)]
fig, ax = plt.subplots(figsize=(SINGLE, 2.9))
y = np.arange(len(rows))[::-1]
for yi, (l, v, c) in zip(y, rows):
    ax.barh(yi, v, color=c, height=0.66)
    ax.text(v + 400, yi, f"{v:,}", va="center", fontsize=7, color=c if c == FOC else INK)
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=7.5)
ax.get_yticklabels()[-1].set_color(FOC)
ax.set_xlim(0, 37500); ax.set_xticks([0, 10000, 20000, 30000]); ax.set_xticklabels(["0", "10,000", "20,000", "30,000"])
ax.set_xlabel("Number of genes"); ax.tick_params(axis="y", length=0)
save(fig, "FigureS1.png")

# ---------------- Figure 3: Shapley explanations ----------------
G = pd.read_csv(R + "/05_comagnet/genes.csv").set_index("gene")
COL = {"E": BLUE, "C": TEAL, "U": GOLD}; NAME = {"E": "Expression", "C": "Copy number", "U": "Mutation"}
genes = [("PIK3CA", "I"), ("ERBB2", "I"), ("GRB7", "I"), ("TP53", "R"), ("CDH1", "R")]
fig, ax = plt.subplots(figsize=(SINGLE, 2.2))
for k, (g, h) in enumerate(genes[::-1]):
    left = 0
    for a in "ECU":
        v = G.loc[g, f"phi_{h}_{a}"]
        if v > 1e-9:
            ax.barh(k, v, left=left, color=COL[a], height=0.6, edgecolor="white", linewidth=0.6)
            ax.text(left + v / 2, k, f"{v:.3f}", ha="center", va="center", color="white", fontsize=6.5)
            left += v
    ax.text(left + 0.008, k, f"T = {G.loc[g, 'T_' + h]:.3f}", va="center", fontsize=7, color=INK)
ax.set_yticks(range(5))
ax.set_yticklabels([f"{g} ({'inhibit' if h == 'I' else 'restore'})" for g, h in genes[::-1]], fontsize=7.5)
for t in ax.get_yticklabels(): t.set_style("italic")
ax.set_xlim(0, 0.5); ax.set_xlabel("Shapley value"); ax.tick_params(axis="y", length=0)
ax.legend(handles=[Patch(color=COL[a], label=NAME[a]) for a in "ECU"], ncol=3, fontsize=7,
          loc="lower center", bbox_to_anchor=(0.42, 1.0))
save(fig, "Figure2.png")

# ---------------- Figure 4: sensitivity heatmap ----------------
A = pd.read_csv(R + "/05_comagnet/ablation_sensitivity.csv").set_index("run")
order = [("remove agent E", "Expression agent removed"), ("remove agent M", "Methylation agent removed"),
         ("remove agent C", "Copy number agent removed"), ("remove agent U", "Mutation agent removed"),
         ("tau=0.0", "τ = 0"), ("tau=0.15", "τ = 0.15"), ("tau=0.35", "τ = 0.35"),
         ("beta=0", "β = 0"), ("beta=0.15", "β = 0.15"), ("beta=0.6", "β = 0.60"),
         ("delta=0", "δ = 0"), ("delta=0.25", "δ = 0.25"), ("delta=1.0", "δ = 1.0"),
         ("mu=0", "μ = 0"), ("mu=0.05", "μ = 0.05"), ("mu=0.3", "μ = 0.30"),
         ("network rewired (degree-preserving, seed 7)", "Network rewired, degree kept")]
M = np.array([[A.loc[k, "top100_overlap"] / 100, A.loc[k, "spearman_T"]] for k, _ in order])
fig, ax = plt.subplots(figsize=(SINGLE, 3.6))
im = ax.imshow(M, cmap="Blues", vmin=0, vmax=1, aspect="auto")
for i in range(M.shape[0]):
    for j in range(2):
        v = M[i, j]; s = f"{int(round(v * 100))}" if j == 0 else f"{v:.3f}"
        ax.text(j, i, s, ha="center", va="center", fontsize=7, color="white" if v > 0.6 else INK)
ax.set_xticks([0, 1]); ax.set_xticklabels(["Top 100 genes\nretained", "Spearman ρ\nof score T"], fontsize=7.5)
ax.xaxis.tick_top(); ax.set_yticks(range(len(order))); ax.set_yticklabels([o[1] for o in order], fontsize=7.5)
ax.tick_params(length=0)
for s in ax.spines.values(): s.set_visible(False)
for yline in [3.5, 6.5, 9.5, 12.5, 15.5]:
    ax.axhline(yline, color="white", lw=2)
cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.ax.tick_params(labelsize=7); cb.outline.set_visible(False)
cb.set_label("Agreement with default run", fontsize=7.5)
save(fig, "Figure3.png")

# ---------------- Figure 5: ROC and PR curves ----------------
S = pd.read_csv(R + "/05_comagnet/benchmark/roc_pr_scores.csv", index_col=0)
y = S.pop("label").values
from sklearn.metrics import roc_curve, precision_recall_curve, roc_auc_score, average_precision_score
style = {"CoMAG-Net": (FOC, "-", 1.6), "Borda count": (BLUE, "--", 1.0), "PNS": (MID, "-", 1.0),
         "TOPSIS": (GREY, "-.", 1.0), "Coalition game only": (BLUE, "-", 1.0), "Network degree": (GREY, ":", 1.2)}
order5 = ["CoMAG-Net", "Borda count", "PNS", "TOPSIS", "Network degree", "Coalition game only"]
fig, axs = plt.subplots(1, 2, figsize=(DOUBLE, 3.0), gridspec_kw={"wspace": 0.32})
for m in order5:
    c, ls, lw = style[m]
    fpr, tpr, _ = roc_curve(y, S[m].values)
    axs[0].plot(fpr, tpr, color=c, ls=ls, lw=lw, label=f"{m} ({roc_auc_score(y, S[m].values):.3f})")
    pr, rc, _ = precision_recall_curve(y, S[m].values)
    axs[1].plot(rc, pr, color=c, ls=ls, lw=lw, label=f"{m} ({average_precision_score(y, S[m].values):.3f})")
axs[0].plot([0, 1], [0, 1], color=LIGHT, lw=0.8, zorder=0)
axs[1].axhline(y.mean(), color=LIGHT, lw=0.8, zorder=0)
axs[0].set_xlabel("False positive rate"); axs[0].set_ylabel("True positive rate")
axs[1].set_xlabel("Recall"); axs[1].set_ylabel("Precision")
axs[0].set_xlim(0, 1); axs[0].set_ylim(0, 1.01); axs[1].set_xlim(0, 1); axs[1].set_ylim(0, 0.25)
axs[0].legend(title="AUROC", title_fontsize=7.5, fontsize=7, loc="lower right")
axs[1].legend(title="Average precision", title_fontsize=7.5, fontsize=7, loc="upper right")
letter(axs[0], "a", -0.16); letter(axs[1], "b", -0.16)
save(fig, "Figure4.png")

# ---------------- Figure 6: ablations, grouped bars with CI ----------------
V = pd.read_csv(R + "/05_comagnet/benchmark/benchmark_comagnet_v2.csv").set_index("method")
rows6 = [("CoMAG-Net v2 (all agents, logistic coordinator)", "CoMAG-Net\n(full)"),
         ("Ablation: without tumour expression", "Without\ntumour\nexpression"),
         ("Ablation: without game outputs", "Without\ngame\noutputs"),
         ("Control: druggability alone", "Druggability\nalone"),
         ("Ablation: without druggability", "Without\ndruggability"),
         ("Ablation: omics agents only (with game)", "Omics\nagents only"),
         ("PPI-based Neighbourhood Scoring (PNS)", "PNS\n(best\nbaseline)"),
         ("CoMAG-Net v1 (game only)", "Coalition\ngame only")]
mets = [("AUROC", "AUROC", INK), ("AUROC_coverage_strat", "Coverage stratified AUROC", BLUE),
        ("AUROC_degree_strat", "Degree stratified AUROC", GREY)]
fig, ax = plt.subplots(figsize=(DOUBLE, 2.8))
x = np.arange(len(rows6)); w = 0.26
for j, (col, lab, c) in enumerate(mets):
    v = np.array([V.loc[r, col] for r, _ in rows6]); lo = np.array([V.loc[r, col + "_lo"] for r, _ in rows6])
    hi = np.array([V.loc[r, col + "_hi"] for r, _ in rows6])
    ax.bar(x + (j - 1) * w, v, w * 0.92, color=c, label=lab,
           yerr=[v - lo, hi - v], error_kw=dict(lw=0.7, capsize=1.6, ecolor="#333333"))
ax.axhline(0.5, color=FOC, lw=0.8, ls="--"); ax.text(-0.55, 0.505, "chance", fontsize=6.5, color=FOC, ha="left", va="bottom")
ax.set_xticks(x); ax.set_xticklabels([r[1] for r in rows6], fontsize=7.2); ax.set_xlim(-0.6, len(rows6) - 0.4)
ax.set_ylim(0.3, 0.92); ax.set_ylabel("Area under the ROC curve")
ax.yaxis.grid(True, color="#eceff1", lw=0.6); ax.set_axisbelow(True)
ax.legend(ncol=3, fontsize=7.5, loc="upper right", bbox_to_anchor=(1.0, 1.08))
ax.get_xticklabels()[0].set_fontweight("bold")
save(fig, "Figure5.png")

# ---------------- Figure 7: coordinator weights ----------------
W = pd.read_csv(R + "/05_comagnet/benchmark/comagnet_v2_coordinator_weights.csv").set_index("message").iloc[:, 0].sort_values()
nm = {"druggability": "Druggability", "H": "Network context H", "support_R": "Restoration support",
      "T_I": "Game score T$_I$", "tumour_expression": "Tumour expression", "E": "Expression score",
      "M": "Methylation score", "D": "Disease relevance D", "U": "Mutation score", "C": "Copy number score",
      "C_dir": "Directional confidence", "support_I": "Inhibition support", "T_R": "Game score T$_R$"}
fig, ax = plt.subplots(figsize=(SINGLE, 2.6))
cols = [FOC if k in ("druggability", "tumour_expression") else (BLUE if k in ("T_I", "T_R", "C_dir") else MID) for k in W.index]
ax.barh(range(len(W)), W.values, color=cols, height=0.62); ax.axvline(0, color=INK, lw=0.6)
ax.set_yticks(range(len(W))); ax.set_yticklabels([nm[k] for k in W.index], fontsize=7.5); ax.tick_params(axis="y", length=0)
for i, v in enumerate(W.values):
    ax.text(v + (0.04 if v >= 0 else -0.04), i, f"{v:+.2f}", va="center", ha="left" if v >= 0 else "right", fontsize=6.5)
ax.set_xlim(-1.7, 1.85); ax.set_xlabel("Mean standardised coefficient")
save(fig, "FigureS2.png")
print("done")
