"""Figure 6 (robustness checks) and Figure S1 (PCA). Run from the repo root:
python robustness/make_robustness_figures.py <folder with counts_matrix.csv and metadata.csv> figures"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf

D, OUT = sys.argv[1], sys.argv[2]
BLUE, ORANGE, AQUA, GREY, INK, INK2 = "#257de0", "#f47230", "#00b894", "#bdbdbd", "#191919", "#666666"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": "#999999", "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300})
GROUPS = [("RHIN", "Controls (RHI)", AQUA), ("CTEM", "Early CTE", BLUE), ("CTES", "Late CTE", ORANGE)]

s = pd.read_csv("robustness/sample_scores.csv", index_col=0)
eff = pd.read_csv("robustness/score_effects_ci.csv")
pw = pd.read_csv("robustness/power_subsample_results.csv")
s["group"] = s.index.str[:4]
ribo = "Ribosomal (cytoplasmic RPL/RPS)"

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), gridspec_kw={"width_ratios": [1.1, 1.2, 1]})
# A: ribosomal score vs age, with the control age trend
ax = axes[0]
for g, name, c in GROUPS:
    t = s[s.group == g]
    ax.scatter(t.age_at_death, t[ribo], s=24, color=c, alpha=0.85, edgecolor="white", lw=0.6, label=name, zorder=3)
ctrl = s[s.group == "RHIN"]
b = np.polyfit(ctrl.age_at_death, ctrl[ribo], 1)
xs = np.linspace(18, 93, 50)
ax.plot(xs, np.polyval(b, xs), color=AQUA, lw=2, ls="--", zorder=2)
ax.axvspan(86, 94, color="#f3f3f3", zorder=0); ax.text(89.5, ax.get_ylim()[1]*0.9 if ax.get_ylim()[1] > 0 else 0.5, "no\ncontrols", ha="center", fontsize=7.5, color=INK2)
ax.set_xlabel("Age at death (years)"); ax.set_ylabel("Ribosomal gene score (mean z)")
ax.set_title("A", loc="left", fontsize=13); ax.legend(frameon=False, fontsize=8, loc="lower right"); ax.grid(color="#f0f0f0", zorder=0)

# B: adjusted score differences with 95% CI
ax = axes[1]
order = ["Ribosomal_cytoplasmic_RPL_RPS", "Oxidative_phosphorylation", "Neurons", "Astrocytes", "Microglia", "Oligodendrocytes", "Endothelial"]
labels = ["Ribosomal proteins", "Oxidative phosphorylation", "Neurons", "Astrocytes", "Microglia", "Oligodendrocytes", "Endothelial"]
for j, (g, c, dy) in enumerate([("CTES", ORANGE, -0.15), ("CTEM", BLUE, 0.15)]):
    for i, sc in enumerate(order):
        r = eff[(eff.score == sc) & (eff.group == g)].iloc[0]
        y = len(order) - 1 - i + dy
        ax.plot([r.lo, r.hi], [y, y], color=c, lw=2, zorder=3)
        ax.scatter([r.beta], [y], s=34, color=c if r.p < 0.05 else "white", edgecolor=c, lw=1.6, zorder=4,
                   label=({"CTES": "Late CTE", "CTEM": "Early CTE"}[g] if i == 0 else None))
ax.axvline(0, color="#999999", lw=0.8)
ax.set_yticks(range(len(order))); ax.set_yticklabels(labels[::-1])
ax.set_xlabel("Difference from controls (SD), adjusted for age, RIN, batch")
ax.set_title("B", loc="left", fontsize=13); ax.legend(frameon=False, fontsize=8, loc="upper right"); ax.grid(axis="x", color="#f0f0f0", zorder=0)

# C: subsampling
ax = axes[2]
v = pw.sig_genes.values
bins = [0, 1, 20, 100, 500, 1000, 2000, 3000, 5000]
lab = ["0", "1–19", "20–99", "100–499", "500–999", "1,000–1,999", "2,000–2,999", "≥3,000"]
cnt = np.histogram(v, bins=bins)[0]
ax.bar(range(len(cnt)), cnt, color=ORANGE, width=0.75, zorder=3)
ax.set_xticks(range(len(cnt))); ax.set_xticklabels(lab, rotation=40, ha="right", fontsize=8)
ax.set_ylabel("Subsamples (of 25)"); ax.set_xlabel("Significant genes\n(13 random late CTE vs 10 controls)")
ax.annotate("Early CTE vs controls\n(13 vs 10): 19 genes", xy=(1, cnt[1] + 0.05), xytext=(2.6, max(cnt) * 0.62), fontsize=8, color=INK, ha="center",
            arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8))
ax.set_title("C", loc="left", fontsize=13); ax.grid(axis="y", color="#f0f0f0", zorder=0)
fig.tight_layout(); fig.savefig(f"{OUT}/fig6_robustness_checks.png"); plt.close(fig)

# Figure S1: PCA of log-normalised expression, top 1,000 variable genes
c = pd.read_csv(f"{D}/counts_matrix.csv", index_col=0).round().astype(int)
meta = pd.read_csv(f"{D}/metadata.csv").set_index("sample_id"); meta["group"] = meta.index.str[:4]
c = c[meta.index]; expr = c[(c > 0).all(axis=1)]; lg = np.log(expr)
sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median(axis=0))
x = np.log2(c.div(sf, axis=1) + 1); x = x[(c >= 10).sum(axis=1) >= 10]
top = x.loc[x.var(axis=1).sort_values(ascending=False).index[:1000]]
z = top.sub(top.mean(axis=1), axis=0).T.values
u, sv, vt = np.linalg.svd(z, full_matrices=False); pcs = u * sv; ve = sv**2 / (sv**2).sum()
fig, axes = plt.subplots(1, 3, figsize=(13, 4))
for ax, (key, title) in zip(axes, [("group", "A  Group"), ("batch", "B  Sequencing batch"), ("age_at_death", "C  Age at death")]):
    if key == "group":
        for g, name, col in GROUPS:
            m = (meta.group == g).values; ax.scatter(pcs[m, 0], pcs[m, 1], s=22, color=col, edgecolor="white", lw=0.5, label=name)
        ax.legend(frameon=False, fontsize=8)
    elif key == "batch":
        for b_, col in zip(sorted(meta.batch.unique()), ["#257de0", "#f47230", "#00b894", "#9887ef"]):
            m = (meta.batch == b_).values; ax.scatter(pcs[m, 0], pcs[m, 1], s=22, color=col, edgecolor="white", lw=0.5, label=b_)
        ax.legend(frameon=False, fontsize=8)
    else:
        sc = ax.scatter(pcs[:, 0], pcs[:, 1], s=22, c=meta.age_at_death, cmap="Blues", edgecolor="#888888", lw=0.3)
        plt.colorbar(sc, ax=ax, label="years")
    ax.set_xlabel(f"PC1 ({ve[0]*100:.0f}% of variance)"); ax.set_ylabel(f"PC2 ({ve[1]*100:.0f}%)"); ax.set_title(title, loc="left")
fig.tight_layout(); fig.savefig(f"{OUT}/figS1_pca.png"); plt.close(fig)
rin_r = np.corrcoef(pcs[:, 0], meta.RIN)[0, 1]; age_r = np.corrcoef(pcs[:, 0], meta.age_at_death)[0, 1]
print(f"PC1 {ve[0]*100:.1f}% PC2 {ve[1]*100:.1f}%  r(PC1,RIN)={rin_r:.2f} r(PC1,age)={age_r:.2f} r(PC2,RIN)={np.corrcoef(pcs[:,1],meta.RIN)[0,1]:.2f} r(PC2,age)={np.corrcoef(pcs[:,1],meta.age_at_death)[0,1]:.2f}")
