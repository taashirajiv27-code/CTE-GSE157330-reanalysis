"""
read_geo_samples.py
Reads a GEO series matrix file (GSE157330_series_matrix.txt or .txt.gz) and writes a tidy table of
per-sample information: GEO accession, sample title, and every 'key: value' characteristic.

Usage (run from CTE_PROJECT):
    python read_geo_samples.py
It looks for a file with 'series_matrix' in its name in Downloads and in the current folder.
To point at a specific file:
    python read_geo_samples.py "C:\\path\\to\\GSE157330_series_matrix.txt.gz"

Output: geo_sample_info.csv, plus a printed list of the columns found.
Needs: pip install pandas
"""
import glob
import gzip
import os
import sys

import pandas as pd


def find_file():
    if len(sys.argv) > 1:
        return sys.argv[1]
    here = glob.glob("*series_matrix*")
    downloads = glob.glob(os.path.join(os.path.expanduser("~"), "Downloads", "*series_matrix*"))
    hits = here + downloads
    if not hits:
        sys.exit("No series matrix file found. Download it from the GEO page, or pass its path.")
    if len(hits) > 1:
        print("Several candidates found; using the first:")
        for h in hits:
            print("   ", h)
    return hits[0]


def open_text(path):
    if path.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def main():
    path = find_file()
    print("Reading:", path)
    titles, accessions, chars = None, None, []
    with open_text(path) as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            parts = line.rstrip("\n").split("\t")
            key, vals = parts[0], [v.strip().strip('"') for v in parts[1:]]
            if key == "!Sample_title":
                titles = vals
            elif key == "!Sample_geo_accession":
                accessions = vals
            elif key.startswith("!Sample_characteristics"):
                chars.append(vals)

    if titles is None:
        sys.exit("No !Sample_title line found. Is this a series matrix file?")
    table = pd.DataFrame({"sample_title": titles})
    if accessions:
        table.insert(0, "geo_accession", accessions)

    # Each characteristics row holds 'key: value' per sample; use the key as the column name
    for row in chars:
        keys = {v.split(": ", 1)[0] for v in row if ": " in v}
        name = sorted(keys)[0] if len(keys) == 1 else "characteristics_" + str(len(table.columns))
        table[name] = [v.split(": ", 1)[1] if ": " in v else v for v in row]

    table.to_csv("geo_sample_info.csv", index=False)
    print(f"\n{len(table)} samples. Columns found:")
    for c in table.columns:
        print("  -", c)
    print("\nFirst rows:")
    print(table.head(8).to_string(index=False))
    print("\nSaved geo_sample_info.csv")


if __name__ == "__main__":
    main()
