import numpy as np, pandas as pd, re
import statsmodels.formula.api as smf
from scipy.stats import spearmanr
D="."
c = pd.read_csv(f"{D}/counts_matrix.csv", index_col=0)
c = c.round().astype(int)
meta = pd.read_csv(f"{D}/metadata.csv").set_index("sample_id")
meta["group"] = meta.index.str[:4]
c = c[meta.index]
# DESeq2 median-of-ratios size factors
expr = c[(c > 0).all(axis=1)]
lg = np.log(expr)
sf = np.exp((lg.sub(lg.mean(axis=1), axis=0)).median(axis=0))
norm = np.log2(c.div(sf, axis=1) + 1)
keep = (c >= 10).sum(axis=1) >= 10
norm = norm[keep]
z = norm.sub(norm.mean(axis=1), axis=0).div(norm.std(axis=1), axis=0)

sets = {
 "Ribosomal (cytoplasmic RPL/RPS)": [g for g in norm.index if re.fullmatch(r"RP[LS]\d+[A-Z]?\d?|RPLP[0-2]|RPS27A|RPL13A|RPL36A|RPL37A", g) and not re.search(r"P\d+$", g.replace("RPLP","RPLx"))],
 "Oxidative phosphorylation": [g for g in norm.index if re.match(r"NDUF[ABSCV]\d|COX[4-8][A-C]?\d?|ATP5|UQCR|SDH[ABCD]$", g)],
 "Neurons": ["SNAP25","SYT1","RBFOX3","STMN2","GAD1","GAD2","SLC17A7","NEFL"],
 "Astrocytes": ["GFAP","AQP4","ALDH1L1","SLC1A2","SLC1A3","GJA1"],
 "Microglia": ["CX3CR1","P2RY12","CSF1R","C1QA","C1QB","AIF1"],
 "Oligodendrocytes": ["MBP","MOG","PLP1","MOBP","MAG","OLIG2"],
 "Endothelial": ["CLDN5","FLT1","PECAM1","VWF"],
}
rows=[]; S = pd.DataFrame(index=meta.index)
for name, genes in sets.items():
    g = [x for x in genes if x in z.index]
    S[name] = z.loc[g].mean(axis=0)
    d = meta.join(S[name].rename("score"))
    d["age_z"] = (d.age_at_death - d.age_at_death.mean())/d.age_at_death.std()
    d["rin_z"] = (d.RIN - d.RIN.mean())/d.RIN.std()
    m = smf.ols("score ~ C(group, Treatment('RHIN')) + age_z + rin_z + C(batch)", d).fit()
    def coef(k):
        key=[i for i in m.params.index if k in i][0]; return m.params[key], m.pvalues[key]
    bS,pS = coef("CTES"); bM,pM = coef("CTEM")
    rin_b, rin_p = m.params["rin_z"], m.pvalues["rin_z"]
    rho_all = spearmanr(d.score, d.RIN)
    within = {g: spearmanr(d.loc[d.group==g,"score"], d.loc[d.group==g,"RIN"]) for g in ["RHIN","CTEM","CTES"]}
    rows.append({"score": name, "n_genes": len(g),
      "late_vs_ctrl_beta": round(bS,3), "late_vs_ctrl_p": pS, "early_vs_ctrl_beta": round(bM,3), "early_vs_ctrl_p": pM,
      "RIN_beta": round(rin_b,3), "RIN_p": rin_p, "rho_RIN_all": round(rho_all.correlation,2),
      **{f"rho_RIN_{g}": round(v.correlation,2) for g,v in within.items()},
      **{f"p_rho_RIN_{g}": v.pvalue for g,v in within.items()},
      **{f"mean_{g}": round(d.loc[d.group==g,'score'].mean(),3) for g in ["RHIN","CTEM","CTES"]}})
res = pd.DataFrame(rows)
pd.set_option("display.width",250); pd.set_option("display.max_columns",30)
print(res.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
res.to_csv("score_models.csv", index=False)
S.join(meta).to_csv("sample_scores.csv")
# Ribosome adjusted for neuronal score
d = meta.join(S); d.columns=[x.replace(" ","_").replace("(","").replace(")","").replace("/","_") for x in d.columns]
d["age_z"]=(d.age_at_death-d.age_at_death.mean())/d.age_at_death.std(); d["rin_z"]=(d.RIN-d.RIN.mean())/d.RIN.std()
for col in ["Ribosomal_cytoplasmic_RPL_RPS","Oxidative_phosphorylation"]:
    m = smf.ols(f"{col} ~ C(group, Treatment('RHIN')) + age_z + rin_z + C(batch) + Neurons", d).fit()
    k=[i for i in m.params.index if "CTES" in i][0]
    print(col, "adjusted for neuron score: late beta", round(m.params[k],3), "p", f"{m.pvalues[k]:.3g}", "| neuron beta", round(m.params['Neurons'],3), f"p {m.pvalues['Neurons']:.3g}")
print("ribo genes:", sets["Ribosomal (cytoplasmic RPL/RPS)"][:8], len([g for g in sets['Ribosomal (cytoplasmic RPL/RPS)'] if g in z.index]))
