"""
prepare_inputs.py
Turns the raw GSE157330 htseq counts export into the files the DESeq2 pipeline needs:

    counts_matrix.csv       genes x samples, raw counts (duplicate gene symbols summed)
    sample_sheet.csv        sample_id, group  (group = prefix of the sample ID)
    metadata_template.csv   sample_id, group, age_at_death, RIN, batch (blank, for you to fill in)

Groups, from the sample ID prefix:
    CTEM = low-stage CTE   CTES = high-stage CTE
    RHIN = RHI controls (repetitive head impact exposure, NO CTE pathology; not rhinencephalon)

Usage:
    1. Edit RAW_PATH below. It can be the counts file itself OR the folder that contains it.
    2. Open a terminal in the folder where you want the outputs and run:
           python prepare_inputs.py
Needs: pip install pandas
"""

import os
import sys

import pandas as pd

# ---------------------------------------------------------------------------
# EDIT THIS. Keep the r before the quotes so Windows backslashes work.
# ---------------------------------------------------------------------------
RAW_PATH = r"C:\Users\taash\OneDrive\Desktop\CTE_PROJECT\GSE157330_all_htseq_counts_InterNERev.csv"

OUT_DIR = "."   # outputs go to the folder you run the script from

# What the paper reports: 53 high-stage cases, 13 low-stage cases, 10 controls
EXPECTED_COUNTS = {"CTES": 53, "CTEM": 13, "RHIN": 10}
KEY_GENES = ["GFAP", "FKBP5", "FAM107B", "EFHD1", "AC117453.1"]


def find_counts_file(path):
    """Accept a file, or a folder that contains exactly one counts file."""
    if os.path.isfile(path):
        return path
    if os.path.isdir(path):
        found = []
        for root, _, files in os.walk(path):
            for name in files:
                if name.lower().endswith((".csv", ".tsv", ".txt", ".csv.gz", ".txt.gz")):
                    found.append(os.path.join(root, name))
        if len(found) == 1:
            print(f"Found counts file inside the folder: {found[0]}")
            return found[0]
        if not found:
            sys.exit(f"The folder exists but holds no csv/tsv/txt file: {path}")
        print("The folder holds several candidate files:")
        for f in found:
            print("   ", f)
        sys.exit("Set RAW_PATH to the one that holds the counts.")
    sys.exit(f"RAW_PATH does not exist: {path}")


def read_table(path):
    """Read comma- or tab-separated; fall back to tab if the comma read gives one column."""
    df = pd.read_csv(path)
    if df.shape[1] == 1:
        df = pd.read_csv(path, sep="\t")
    return df


def main():
    raw_file = find_counts_file(RAW_PATH)
    df = read_table(raw_file)
    print(f"Raw file: {df.shape[0]} rows x {df.shape[1]} columns")

    for col in ["Name", "Gene_Name"]:
        if col not in df.columns:
            print("Columns found:", list(df.columns)[:8], "...")
            sys.exit(f"Expected a '{col}' column. Check that RAW_PATH is the counts file.")

    sample_cols = [c for c in df.columns if c not in ("Name", "Gene_Name")]
    if len(set(sample_cols)) != len(sample_cols):
        sys.exit("Duplicate sample IDs in the header. Fix the file before continuing.")

    # Sample sheet: group = prefix of the sample ID
    sheet = pd.DataFrame({
        "sample_id": sample_cols,
        "group": [c.split("_")[0] for c in sample_cols],
    })
    print("\nSamples per group:")
    observed = sheet["group"].value_counts()
    print(observed.to_string())
    for grp, expected in EXPECTED_COUNTS.items():
        got = int(observed.get(grp, 0))
        if got != expected:
            print(f"  [check] {grp}: found {got}, the paper reports {expected}")
    unknown = set(observed.index) - set(EXPECTED_COUNTS)
    if unknown:
        print(f"  [check] unexpected group prefixes: {sorted(unknown)}")

    # Counts: raw htseq counts should be non-negative whole numbers
    values = df[sample_cols]
    if (values < 0).any().any():
        sys.exit("Negative values found. DESeq2 needs raw counts.")
    if ((values % 1) != 0).any().any():
        print("[warning] Non-integer values found. DESeq2 needs raw counts, not normalised values.")

    # Genes: drop rows with no gene symbol, sum duplicates
    missing = df["Gene_Name"].isna().sum()
    if missing:
        print(f"\n{missing} rows have no Gene_Name and are dropped.")
        df = df.dropna(subset=["Gene_Name"])
    n_dup = df["Gene_Name"].duplicated().sum()
    print(f"{n_dup} duplicate gene symbols (several Ensembl IDs, same symbol); counts are summed.")

    counts = df.drop(columns=["Name"]).groupby("Gene_Name", as_index=True).sum()
    counts.index.name = None
    counts = counts.round().astype(int)

    os.makedirs(OUT_DIR, exist_ok=True)
    counts.to_csv(os.path.join(OUT_DIR, "counts_matrix.csv"))
    sheet.to_csv(os.path.join(OUT_DIR, "sample_sheet.csv"), index=False)
    print(f"\ncounts_matrix.csv: {counts.shape[0]} gene symbols x {counts.shape[1]} samples")
    print("sample_sheet.csv written")

    template = os.path.join(OUT_DIR, "metadata_template.csv")
    out = sheet.copy()
    for col in ["age_at_death", "RIN", "batch"]:
        out[col] = ""
    out.to_csv(template, index=False)
    print("metadata_template.csv written: fill in age_at_death, RIN and batch, then save it as")
    print("metadata.csv (only sample_id and the three covariate columns are read).")

    print("\nKey genes present in the counts:")
    for g in KEY_GENES:
        print(f"  {g}: {'present' if g in counts.index else 'MISSING'}")


if __name__ == "__main__":
    main()
