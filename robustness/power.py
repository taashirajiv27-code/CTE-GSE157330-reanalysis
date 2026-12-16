import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cte_deseq2_pipeline_v2 as pipe
counts, meta, covs = pipe.load_inputs()
rng = np.random.default_rng(2026)
ctes = meta.index[meta.condition == "CTES"]
out = []
for i in range(25):
    pick = rng.choice(ctes, 13, replace=False)
    m = meta.loc[list(pick) + list(meta.index[meta.condition == "RHIN"])]
    try:
        r = pipe.run_one(counts, m, "CTES", covs)
        n = int((r.padj < 0.05).sum())
    except Exception as e:
        n = np.nan; print("fail", e)
    out.append({"iteration": i + 1, "sig_genes": n, "mean_age_subsample": round(m.loc[pick, "age_at_death"].mean(), 3)})
    pd.DataFrame(out).to_csv("robustness/power_subsample_results.csv", index=False)
    print(i + 1, n, flush=True)
