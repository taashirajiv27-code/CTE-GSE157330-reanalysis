"""
make_metadata.py
Builds metadata.csv for the DESeq2 pipeline from geo_sample_info.csv (made by read_geo_samples.py).

Reads:   geo_sample_info.csv, sample_sheet.csv (made by prepare_inputs.py)
Writes:  metadata.csv                 sample_id, age_at_death, RIN, batch
         metadata_group_summary.csv   age, RIN and batch by group (for your Methods and Limitations)

It checks that every sample in your counts has a metadata row, that the values are usable,
and shows how age, RIN and batch differ between groups, because that decides how much
adjustment can help.

Run from CTE_PROJECT:   python make_metadata.py
Needs: pip install pandas
"""
import sys

import pandas as pd

GEO_FILE = "geo_sample_info.csv"
SHEET_FILE = "sample_sheet.csv"

# Column names as printed by read_geo_samples.py for GSE157330
COLUMN_MAP = {
    "sample_title": "sample_id",
    "age at death": "age_at_death",
    "rin": "RIN",
    "seq_batch": "batch",
}


def main():
    geo = pd.read_csv(GEO_FILE)
    sheet = pd.read_csv(SHEET_FILE)

    missing_cols = [c for c in COLUMN_MAP if c not in geo.columns]
    if missing_cols:
        print("Columns in", GEO_FILE, ":", list(geo.columns))
        sys.exit(f"Missing expected columns: {missing_cols}. Edit COLUMN_MAP at the top of the script.")

    meta = geo[list(COLUMN_MAP)].rename(columns=COLUMN_MAP)
    meta["sample_id"] = meta["sample_id"].astype(str).str.strip()
    meta["age_at_death"] = pd.to_numeric(meta["age_at_death"], errors="coerce")
    meta["RIN"] = pd.to_numeric(meta["RIN"], errors="coerce")
    meta["batch"] = meta["batch"].astype(str).str.strip()

    # 1. Every sample in the counts must have a metadata row, and the other way round
    need, have = set(sheet["sample_id"]), set(meta["sample_id"])
    if need - have:
        print("In your counts but not in GEO metadata:", sorted(need - have))
    if have - need:
        print("In GEO metadata but not in your counts:", sorted(have - need))
    if meta["sample_id"].duplicated().any():
        sys.exit("Duplicate sample IDs in the GEO table. Fix before continuing.")
    meta = meta[meta["sample_id"].isin(need)]

    # 2. Values must be usable
    bad = meta[meta[["age_at_death", "RIN", "batch"]].isna().any(axis=1) | (meta["batch"].isin(["", "nan"]))]
    if len(bad):
        print(f"\n[warning] {len(bad)} samples have a missing or non-numeric value:")
        print(bad.to_string(index=False))
    meta = meta.set_index("sample_id").loc[sheet["sample_id"].where(sheet["sample_id"].isin(meta["sample_id"])).dropna()]
    meta.reset_index().to_csv("metadata.csv", index=False)
    print(f"\nmetadata.csv written: {len(meta)} of {len(need)} samples")

    # 3. How do the groups differ?
    merged = sheet.merge(meta.reset_index(), on="sample_id")
    summary = merged.groupby("group").agg(
        n=("sample_id", "count"),
        age_mean=("age_at_death", "mean"), age_min=("age_at_death", "min"), age_max=("age_at_death", "max"),
        RIN_mean=("RIN", "mean"), RIN_min=("RIN", "min"), RIN_max=("RIN", "max"),
    ).round(1)
    summary.to_csv("metadata_group_summary.csv")
    print("\nAge and RIN by group:")
    print(summary.to_string())
    print("\nBatch by group (number of samples):")
    print(pd.crosstab(merged["group"], merged["batch"]).to_string())
    print("\nWhat to look for: groups with very different mean age or RIN, or a batch that holds")
    print("almost only one group. Those are the confounders the covariate model has to handle.")


if __name__ == "__main__":
    main()
