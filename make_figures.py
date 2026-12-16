import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

U = sys.argv[1]; OUT = sys.argv[2]
BLUE, ORANGE, AQUA, GREY, INK, INK2 = "#257de0", "#f47230", "#00b894", "#bdbdbd", "#191919", "#666666"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": "#999999",
    "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
    "axes.spines.right": False, "axes.titlesize": 11, "axes.titleweight": "bold", "savefig.dpi": 300})
GROUPS = [("RHIN", "Controls (RHI)", AQUA), ("CTEM", "Early CTE", BLUE), ("CTES", "Late CTE", ORANGE)]

# Fig 1: age and RIN by group
meta = pd.read_csv(f"{U}/CTE_PROJECT/metadata.csv"); meta["group"] = meta.sample_id.str[:4]
fig, axes = plt.subplots(1, 2, figsize=(8, 3.6))
rng = np.random.default_rng(1)
for ax, col, lab in [(axes[0], "age_at_death", "Age at death (years)"), (axes[1], "RIN", "RNA integrity number (RIN)")]:
    for i, (g, name, c) in enumerate(GROUPS):
        v = meta.loc[meta.group == g, col].values
        ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=22, color=c, alpha=0.8, edgecolor="white", linewidth=0.6, zorder=3)
        ax.hlines(np.mean(v), i - 0.28, i + 0.28, color=INK, lw=2, zorder=4)
    ax.set_xticks(range(3)); ax.set_xticklabels([f"{n}\nn={sum(meta.group==g)}" for g, n, _ in GROUPS])
    ax.set_ylabel(lab); ax.grid(axis="y", color="#eeeeee", zorder=0)
axes[0].set_title("Late CTE donors were ~25 years older", loc="left")
axes[1].set_title("RNA quality was similar across groups", loc="left")
fig.text(0.01, 0.01, "Black line = group mean. Source: GEO GSE157330 sample characteristics.", fontsize=8, color=INK2)
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(f"{OUT}/fig1_age_rin_by_group.png"); plt.close(fig)

# Fig 2: volcano, CTES vs RHIN, covariates
r = pd.read_csv(f"{U}/results_deseq2/DESeq2_CTES_vs_RHIN_full_with_covariates.csv", index_col=0).dropna(subset=["padj"])
r["nlp"] = -np.log10(r.padj.clip(lower=1e-300))
sig = r.padj < 0.05; up = sig & (r.log2FoldChange > 0); dn = sig & (r.log2FoldChange < 0)
fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(r.log2FoldChange[~sig], r.nlp[~sig], s=5, color=GREY, alpha=0.5, lw=0, label=f"Not significant ({(~sig).sum():,})")
ax.scatter(r.log2FoldChange[dn], r.nlp[dn], s=9, color=BLUE, alpha=0.8, lw=0, label=f"Down in late CTE ({dn.sum()})")
ax.scatter(r.log2FoldChange[up], r.nlp[up], s=9, color=ORANGE, alpha=0.8, lw=0, label=f"Up in late CTE ({up.sum()})")
ax.axhline(-np.log10(0.05), color=INK2, lw=0.8, ls="--"); ax.text(ax.get_xlim()[0] if False else -6.8, -np.log10(0.05) + 0.05, "padj = 0.05", fontsize=8, color=INK2)
lab = ["GFAP", "FKBP5", "FAM107B", "EFHD1", "AC117453.1", "SLC27A5", "SCN9A", "SYT10", "GRID2", "HTR4"]
for g in lab:
    if g in r.index:
        x, y = r.loc[g, "log2FoldChange"], r.loc[g, "nlp"]
        ax.scatter([x], [y], s=28, facecolor="none", edgecolor=INK, lw=1, zorder=5)
        off = {"SYT10": (-34, 6), "SCN9A": (6, 6), "HTR4": (-30, 6), "GRID2": (6, 4), "FKBP5": (6, 4), "FAM107B": (8, -4), "EFHD1": (8, -8)}.get(g, (5, 4))
        ax.annotate(g, (x, y), xytext=off, textcoords="offset points", fontsize=8, color=INK)
ax.set_xlim(-7, 7)
ax.set_xlabel("log2 fold change (late CTE vs controls)"); ax.set_ylabel("−log10 adjusted p-value")
ax.set_title("Late CTE vs RHI controls, adjusted for age, RIN and batch", loc="left")
ax.legend(frameon=False, fontsize=8, loc="upper left"); ax.grid(color="#f0f0f0", zorder=0)
fig.tight_layout(); fig.savefig(f"{OUT}/fig2_volcano_CTES_vs_RHIN_covariates.png"); plt.close(fig)

# Fig 3: effect of adjustment
mc = pd.read_csv(f"{U}/results_deseq2/model_comparison.csv")
cov = mc[mc.model == "with_covariates"].set_index("comparison")
fig, ax = plt.subplots(figsize=(6.5, 3.8))
comps = [("CTES vs RHIN", "Late CTE vs controls"), ("CTEM vs RHIN", "Early CTE vs controls")]
w = 0.36
for i, (k, name) in enumerate(comps):
    a, b, both = cov.loc[k, "sig_condition_only"], cov.loc[k, "sig_this_model"], cov.loc[k, "sig_in_both"]
    ax.bar(i - w/2 - 0.01, a, w, color=GREY, label="Unadjusted" if i == 0 else None, zorder=3)
    ax.bar(i + w/2 + 0.01, b, w, color=BLUE, label="Adjusted for age, RIN, batch" if i == 0 else None, zorder=3)
    ax.text(i - w/2, a + 30, f"{a:,}", ha="center", fontsize=9, color=INK)
    ax.text(i + w/2, b + 30, f"{b:,}", ha="center", fontsize=9, color=INK)
    ax.text(i, max(a, b) + 140, f"{both} {'gene' if both == 1 else 'genes'} significant in both", ha="center", fontsize=8, color=INK2)
ax.set_xticks(range(2)); ax.set_xticklabels([n for _, n in comps]); ax.tick_params(axis="x", pad=4)
ax.set_ylabel("Genes with padj < 0.05"); ax.set_ylim(0, 2350); ax.grid(axis="y", color="#eeeeee", zorder=0)
ax.set_title("Adjusting for age halved the late-CTE gene list", loc="left")
ax.legend(frameon=False, fontsize=8, loc="upper right"); fig.tight_layout(); fig.savefig(f"{OUT}/fig3_effect_of_adjustment.png"); plt.close(fig)

# Fig 4: top Reactome pathways up and down
E = f"{U}/upload_these"
dn_t = pd.read_csv(f"{E}/Reactome_Pathways_2024_table_CTES_strict_down_with_covariates_significant.csv").nsmallest(8, "Adjusted P-value")
up_t = pd.read_csv(f"{E}/Reactome_Pathways_2024_table_CTES_STRICT_UP_with_covariates_significant.csv").nsmallest(8, "Adjusted P-value")
cc = pd.read_csv(f"{E}/Reactome_Pathways_2024_table_CTES_STRICT_UP_with_covariates_cellcycle.csv")
import textwrap
fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), gridspec_kw={"wspace": 0.9})
for ax, t, c, title in [(axes[0], dn_t, BLUE, "Down in late CTE (777 genes)"), (axes[1], pd.concat([up_t, cc[~cc.Term.isin(up_t.Term)]]), ORANGE, "Up in late CTE (221 genes)")]:
    t = t.iloc[::-1]; v = -np.log10(t["Adjusted P-value"])
    cols = [("#9887ef" if term in set(cc.Term) else c) for term in t.Term]
    ax.barh(range(len(t)), v, color=cols, height=0.7, zorder=3)
    ax.set_yticks(range(len(t))); ax.set_yticklabels([textwrap.fill(f"{a} ({o})", 38) for a, o in zip(t.Term, t.Overlap)], fontsize=8)
    ax.axvline(-np.log10(0.05), color=INK2, lw=0.8, ls="--"); ax.set_xlabel("−log10 adjusted p-value")
    ax.set_title(title, loc="left"); ax.grid(axis="x", color="#eeeeee", zorder=0)
fig.text(0.01, 0.01, "Reactome Pathways 2024 via Enrichr; background = genes tested. Purple = cell-cycle terms. Dashed line = adj p 0.05.", fontsize=8, color=INK2)
fig.subplots_adjust(left=0.24, right=0.98, bottom=0.16, top=0.92); fig.savefig(f"{OUT}/fig4_top_reactome_pathways.png"); plt.close(fig)

# Fig 5: five original genes, before vs after adjustment
c0 = pd.read_csv(f"{U}/results_deseq2/DESeq2_CTES_vs_RHIN_full_condition_only.csv", index_col=0)
genes = ["GFAP", "FKBP5", "FAM107B", "EFHD1", "AC117453.1"]
fig, ax = plt.subplots(figsize=(6.5, 3.8))
for i, g in enumerate(genes):
    for res, dx, c, name in [(c0, -0.12, GREY, "Unadjusted"), (pd.read_csv(f"{U}/results_deseq2/DESeq2_CTES_vs_RHIN_full_with_covariates.csv", index_col=0) if i == 0 else cv, 0.12, BLUE, "Adjusted")]:
        if i == 0 and name == "Adjusted": cv = res
        l, p = res.loc[g, "log2FoldChange"], res.loc[g, "padj"]
        s = p < 0.05
        ax.scatter(i + dx, l, s=60, color=c if s else "white", edgecolor=c, lw=1.8, zorder=4,
                   label=(f"{name}, padj < 0.05" if i == 0 else None))
        ax.text(i + dx + 0.06, l, f"{p:.3f}" if p >= 0.001 else "<0.001", fontsize=7, color=INK2, va="center")
ax.scatter([], [], s=60, color="white", edgecolor=INK2, lw=1.8, label="Hollow = not significant")
ax.axhline(0, color="#999999", lw=0.8); ax.set_xticks(range(5)); ax.set_xticklabels(genes)
ax.set_ylabel("log2 fold change (late CTE vs controls)"); ax.grid(axis="y", color="#eeeeee", zorder=0)
ax.set_title("Only GFAP stays (just) significant after adjustment", loc="left")
ax.legend(frameon=False, fontsize=8, loc="lower left"); fig.tight_layout(); fig.savefig(f"{OUT}/fig5_original_five_genes.png"); plt.close(fig)
print("done")
