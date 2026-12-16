"""
filter_enrichr.py
Filter Enrichr exported .txt tables: keep terms with adjusted p < 0.05 and flag cell-cycle terms.

Usage (run in the folder that holds your exported files):
    python filter_enrichr.py *.txt
    python filter_enrichr.py "KEGG_2026_CTES_STRICT UP.txt"

Wildcards work on Windows too (the script expands them itself), and file names with
spaces are fine.

For each input file it writes:
    <name>_significant.csv   all terms with adjusted p < 0.05
    <name>_cellcycle.csv     significant terms that are about the cell cycle
    <name>_proliferation_senescence.csv   significant proliferation / senescence terms (kept separate)
and one overview table for all files:
    summary_all_files.csv

Needs: pip install pandas
"""

import glob
import os
import re
import sys

import pandas as pd

CUTOFF = 0.05
# Narrow pattern: terms that are really about the cell cycle.
# \b marks a word boundary, so "Recycling" no longer matches "cyclin" and "G12" no longer matches "G1".
CELL_CYCLE = re.compile(
    r"cell cycle|\bG1\b|\bG2\b|S phase|S-phase|\bE2F|mitotic|mitosis|DNA replication|"
    r"checkpoint|\bcyclin|cell division|chromosome segregation",
    re.IGNORECASE,
)
# Related but different: kept in a separate file so they are not mistaken for cell-cycle terms.
RELATED = re.compile(r"proliferation|senescence", re.IGNORECASE)


def find_col(df, options):
    for col in df.columns:
        low = col.lower().strip()
        if any(o in low for o in options):
            return col
    return None


def process(path):
    """Filter one file. Returns a dict for the summary table, or None on failure."""
    df = pd.read_csv(path, sep="\t")          # Enrichr exports are tab-separated
    term_col = find_col(df, ["term", "name"])
    adj_col = next(
        (c for c in df.columns if "adjust" in c.lower() and "old" not in c.lower()), None
    )
    if term_col is None or adj_col is None:
        print(f"\n{path}: could not find term / adjusted p-value columns.")
        print("   Columns found:", list(df.columns))
        return None

    df[adj_col] = pd.to_numeric(df[adj_col], errors="coerce")
    sig = df[df[adj_col] < CUTOFF].sort_values(adj_col)
    cc = sig[sig[term_col].str.contains(CELL_CYCLE, na=False)]
    rel = sig[sig[term_col].str.contains(RELATED, na=False) & ~sig.index.isin(cc.index)]

    base = os.path.splitext(path)[0]
    sig.to_csv(f"{base}_significant.csv", index=False)
    cc.to_csv(f"{base}_cellcycle.csv", index=False)
    rel.to_csv(f"{base}_proliferation_senescence.csv", index=False)

    print(f"\n{path}")
    print(f"  total terms: {len(df)} | significant: {len(sig)} | cell-cycle: {len(cc)} | proliferation/senescence: {len(rel)}")
    if len(cc):
        print(cc[[term_col, adj_col]].head(10).to_string(index=False))

    return {
        "file": os.path.basename(path),
        "total_terms": len(df),
        "significant_adj_p_lt_0.05": len(sig),
        "cell_cycle_terms": len(cc),
        "proliferation_or_senescence_terms": len(rel),
        "best_adj_p": df[adj_col].min(),
        "top_cell_cycle_term": cc.iloc[0][term_col] if len(cc) else "",
    }


if __name__ == "__main__":
    patterns = sys.argv[1:]
    if not patterns:
        sys.exit('Give at least one exported file, e.g. python filter_enrichr.py *.txt')

    files = []
    for p in patterns:
        files.extend(glob.glob(p) or [p])      # expand wildcards ourselves
    files = [f for f in dict.fromkeys(files) if f.lower().endswith(".txt")]
    if not files:
        sys.exit("No .txt files found.")

    rows = [r for r in (process(f) for f in sorted(files)) if r]
    if rows:
        pd.DataFrame(rows).to_csv("summary_all_files.csv", index=False)
        print(f"\nOverview of {len(rows)} files saved to summary_all_files.csv")
