"""
cte_deseq2_pipeline.py
Differential expression for GSE157330 with DESeq2 (via PyDESeq2), one saved script that
regenerates every table from the raw counts.

Groups (sample ID prefix):  CTEM = low-stage CTE, CTES = high-stage CTE,
                            RHIN = RHI controls: repetitive head impact exposure, NO CTE pathology.
(The controls are NOT rhinencephalon tissue.)

Inputs (same folder as this script):
    counts_matrix.csv   genes x samples, raw counts      (made by prepare_inputs.py)
    sample_sheet.csv    columns: sample_id, group        (made by prepare_inputs.py)
    metadata.csv        OPTIONAL. sample_id plus any of: age_at_death, RIN, batch
                        Partial files are fine: whichever of the three columns exist are used.

Models run:
    condition_only        ~ condition
    with_covariates       ~ known covariates + condition        (only if metadata.csv exists)
    with_surrogates       ~ known covariates (if any) + SV1 + SV2 + condition
                          SV = surrogate variables: the main hidden sources of variation left
                          after removing the group difference (typically batch and RNA quality).
                          They CANNOT correct a difference in age between groups: age is part of
                          the group difference, so only a real age column can adjust for it.

Numerical note: age_at_death and RIN are z-scored (mean 0, sd 1) before fitting. This keeps the
model fit stable and does not change the condition effect you are testing.
Genes whose fit fails get an empty padj; the script prints how many.

Run:
    pip install pydeseq2 pandas numpy
    python cte_deseq2_pipeline.py

Outputs (folder results_deseq2/):
    DESeq2_<GROUP>_vs_RHIN_full_<model>.csv
    genelist_<GROUP>_<tier>_<up|down>_<model>.txt   (strict = padj < 0.05)
    background_<GROUP>_<model>.txt                  (genes with a padj, for Enrichr background)
    model_comparison.csv                            how much each model changes the results
Positive log2FoldChange = higher in CTE than in RHI controls.
"""

import os
import sys
import warnings

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# numpy prints thousands of overflow warnings while fitting low-count genes; the number of failed genes
# is reported explicitly instead.
warnings.filterwarnings("ignore", category=RuntimeWarning)

COUNTS_FILE = "counts_matrix.csv"
SAMPLE_SHEET = "sample_sheet.csv"
METADATA_FILE = "metadata.csv"          # optional
OUT_DIR = "results_deseq2"

CONTROL = "RHIN"
CASE_GROUPS = ["CTES", "CTEM"]
MIN_COUNT = 10        # a gene needs at least this many reads ...
MIN_SAMPLES = 10      # ... in at least this many samples (size of the smallest group)
N_SV = 2              # surrogate variables; kept small because the groups are small
STRICT_PADJ = 0.05
RELAXED_P = 0.05      # unadjusted, exploratory tier
RELAXED_LFC = 0.585   # about 1.5-fold


def load_inputs():
    counts = pd.read_csv(COUNTS_FILE, index_col=0)
    sheet = pd.read_csv(SAMPLE_SHEET).set_index("sample_id")
    meta = sheet[["group"]].rename(columns={"group": "condition"})
    covariates = []
    if os.path.exists(METADATA_FILE):
        extra = pd.read_csv(METADATA_FILE).set_index("sample_id")
        covariates = [c for c in ["age_at_death", "RIN", "batch"]
                      if c in extra.columns and extra[c].notna().any()]
        meta = meta.join(extra[covariates], how="left")
        missing = meta[covariates].isna().any(axis=1) if covariates else pd.Series(False, index=meta.index)
        if missing.any():
            print(f"[warning] {missing.sum()} samples lack covariate values and are dropped:")
            print("   ", list(meta.index[missing]))
            meta = meta.loc[~missing]
        if "batch" in covariates:
            meta["batch"] = meta["batch"].astype(str)
        for col in ["age_at_death", "RIN"]:
            if col in covariates:
                meta[col] = (meta[col] - meta[col].mean()) / meta[col].std(ddof=1)
        print(f"[note] covariates found in {METADATA_FILE}: {covariates or 'none'}")
    else:
        print(f"[note] {METADATA_FILE} not found: only condition_only and with_surrogates will run.")
    return counts, meta, covariates


def surrogate_variables(mat, condition, n_sv):
    """Top principal components of the variation left after removing each group's mean."""
    lib = mat.sum(axis=1)
    x = np.log2(mat.div(lib, axis=0) * 1e6 + 1)
    resid = x - x.groupby(condition.values).transform("mean")
    resid = resid - resid.mean(axis=0)
    u, s, _ = np.linalg.svd(resid.values, full_matrices=False)
    sv = u[:, :n_sv] * s[:n_sv]
    sv = (sv - sv.mean(axis=0)) / sv.std(axis=0, ddof=1)
    return pd.DataFrame(sv, index=mat.index, columns=[f"SV{i + 1}" for i in range(n_sv)])


def run_one(counts, meta, case, covariates, n_sv=0):
    sub = meta[meta["condition"].isin([case, CONTROL])].copy()
    mat = counts[sub.index].T
    keep = (mat >= MIN_COUNT).sum(axis=0) >= MIN_SAMPLES
    mat = mat.loc[:, keep]
    terms = list(covariates)
    if n_sv:
        svs = surrogate_variables(mat, sub["condition"], n_sv)
        sub = sub.join(svs)
        terms += list(svs.columns)
    design = "~" + "+".join(terms + ["condition"])
    print(f"  {case} vs {CONTROL}: {sub.shape[0]} samples, {mat.shape[1]} genes, design {design}")

    dds = DeseqDataSet(counts=mat, metadata=sub, design=design, refit_cooks=True, quiet=True)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["condition", case, CONTROL], quiet=True)
    stats.summary()
    res = stats.results_df.copy()
    n_fail = int(res["pvalue"].isna().sum())
    n_nopadj = int(res["padj"].isna().sum())
    print(f"    genes with no p-value: {n_fail}; genes with no padj (includes low-power genes): {n_nopadj}")
    return res


def save(res, case, tag):
    res.to_csv(f"{OUT_DIR}/DESeq2_{case}_vs_{CONTROL}_full_{tag}.csv")
    tested = res.dropna(subset=["padj"])
    with open(f"{OUT_DIR}/background_{case}_{tag}.txt", "w") as fh:
        fh.write("\n".join(tested.index.astype(str)))
    tiers = {
        "strict": tested[tested["padj"] < STRICT_PADJ],
        "relaxed": res[(res["pvalue"] < RELAXED_P) & (res["log2FoldChange"].abs() > RELAXED_LFC)],
    }
    for tier, d in tiers.items():
        for direction, sel in [("up", d["log2FoldChange"] > 0), ("down", d["log2FoldChange"] < 0)]:
            genes = d[sel].sort_values("pvalue").index.astype(str)
            with open(f"{OUT_DIR}/genelist_{case}_{tier}_{direction}_{tag}.txt", "w") as fh:
                fh.write("\n".join(genes))
        print(f"    {tier}: {len(d)} genes ({(d['log2FoldChange'] > 0).sum()} up, "
              f"{(d['log2FoldChange'] < 0).sum()} down)")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    counts, meta, covariates = load_inputs()

    models = {"condition_only": ([], 0)}
    if covariates:
        models["with_covariates"] = (covariates, 0)
    models["with_surrogates"] = (covariates, N_SV)

    results = {}
    for tag, (covs, n_sv) in models.items():
        print(f"\n=== Model: {tag} ===")
        for case in CASE_GROUPS:
            res = run_one(counts, meta, case, covs, n_sv)
            results[(case, tag)] = res
            save(res, case, tag)

    # How much does each adjusted model change the unadjusted one?
    rows = []
    for tag in models:
        if tag == "condition_only":
            continue
        for case in CASE_GROUPS:
            a = results[(case, "condition_only")].dropna(subset=["padj"])
            b = results[(case, tag)].dropna(subset=["padj"])
            shared = a.index.intersection(b.index)
            sig_a = set(a.index[a["padj"] < STRICT_PADJ])
            sig_b = set(b.index[b["padj"] < STRICT_PADJ])
            rows.append({
                "comparison": f"{case} vs {CONTROL}",
                "model": tag,
                "sig_condition_only": len(sig_a),
                "sig_this_model": len(sig_b),
                "sig_in_both": len(sig_a & sig_b),
                "log2FC_correlation": a.loc[shared, "log2FoldChange"].corr(b.loc[shared, "log2FoldChange"]),
            })
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/model_comparison.csv", index=False)
    print("\n=== Effect of adjustment ===")
    print(out.to_string(index=False))

    print("\nKey genes, CTES vs RHIN:")
    for tag in models:
        r = results[("CTES", tag)]
        sel = [g for g in ["GFAP", "FKBP5", "FAM107B", "EFHD1", "AC117453.1"] if g in r.index]
        print(f"  [{tag}]")
        print(r.loc[sel, ["log2FoldChange", "padj"]].round(4).to_string())


if __name__ == "__main__":
    if not os.path.exists(COUNTS_FILE) or not os.path.exists(SAMPLE_SHEET):
        sys.exit("counts_matrix.csv / sample_sheet.csv not found. Run prepare_inputs.py first.")
    main()
