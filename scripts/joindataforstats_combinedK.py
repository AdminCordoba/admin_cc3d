"""
combine_csvs.py
---------------
Recursively walks a root directory, reads all CSV files matching the expected
naming pattern, extracts metadata from filenames, and combines everything into
a single CSV.

Expected filename pattern:
    comb_<N>__hetero_11x11_<DDMMYY>__homo_11x11_<DDMMYY>_<celltype>_<dim>_<linkage>.csv

Example:
    comb_9__hetero_11x11_300126__homo_11x11_050226_A_dim0_single.csv

Extracted columns added to the dataframe:
    - hetero_morphospace : 6-digit date string, e.g. '300126'
    - homo_morphospace   : 6-digit date string, e.g. '050226'
    - celltype           : one of A, B, AB, X
    - dim                : one of dim0, dim1
    - linkage            : one of average, complete, single, ward
"""

import re
import sys
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------------------
# Configuration — edit ROOT_DIR before running
# ---------------------------------------------------------------------------
ROOT_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/combined_K")
OUTPUT_FILE = Path("/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/combined_K/combined_K.csv")

# Regex that matches the filename (stem, without .csv)
# Groups: (hetero_date, homo_date, celltype, dim, linkage)
PATTERN = re.compile(
    r"comb_\d+__hetero_11x11_(\d{6})__homo_11x11_(\d{6})_(AB|A|B|X)_(dim\d+)_(average|complete|single|ward)",
    re.IGNORECASE,
)

CHECKPOINT_KEYWORD = "checkpoint"   # matched case-insensitively in source_file

# ---------------------------------------------------------------------------


def extract_metadata(stem: str) -> dict | None:
    """
    Parse metadata from a CSV filename stem.
    Returns a dict on success, None if the name doesn't match the pattern.
    """
    m = PATTERN.search(stem)
    if not m:
        return None
    return {
        "linkage":            m.group(5).lower(),
        "dim":                m.group(4),
        "celltype":           m.group(3),
        "homo_morphospace":   m.group(2),
        "hetero_morphospace": m.group(1),
    }


def combine_csvs(root: Path) -> pd.DataFrame:
    """
    Walk *root* recursively, read every matching CSV, attach metadata columns,
    and return a single concatenated DataFrame.
    """
    frames = []
    skipped = []

    csv_files = sorted(root.rglob("*.csv"))
    if not csv_files:
        sys.exit(f"No CSV files found under {root.resolve()}")

    for csv_path in csv_files:
        meta = extract_metadata(csv_path.stem)
        if meta is None:
            skipped.append(csv_path)
            continue

        try:
            df = pd.read_csv(csv_path)
        except Exception as exc:
            print(f"  WARNING: could not read {csv_path}: {exc}")
            continue

        # Attach metadata as new columns (placed first for readability)
        for col, val in meta.items():
            df.insert(0, col, val)

        # Optionally keep track of the source file
        df["source_file"] = csv_path.name

        frames.append(df)
        print(f"  OK  {csv_path.relative_to(root)}  →  {len(df)} rows")

    if skipped:
        print(f"\n  Skipped {len(skipped)} file(s) that didn't match the pattern:")
        for p in skipped:
            print(f"    {p.relative_to(root)}")

    if not frames:
        print("\nDEBUG — files found but none matched the pattern:")
        for p in csv_files[:20]:  # show up to 20 as a sample
            print(f"  {p.name}")
        sys.exit("\nNo matching CSV files were loaded. "
                 "Check that ROOT_DIR points to the right folder and that "
                 "filenames follow the expected pattern.")

    combined = pd.concat(frames, ignore_index=True)
    return combined


def main() -> None:
    root = ROOT_DIR.resolve()
    print(f"Scanning: {root}\n")

    combined = combine_csvs(root)

    print(f"\nCombined shape: {combined.shape}")
    print(combined.head())

    # --- Identify checkpoint rows ---------------------------------------
    is_checkpoint = combined["source_file"].str.contains(
        CHECKPOINT_KEYWORD, case=False, regex=False, na=False
    )

    n_rows = int(is_checkpoint.sum())
    n_files = combined.loc[is_checkpoint, "source_file"].nunique()

    print(f"\nCheckpoint files found : {n_files}")
    print(f"Checkpoint rows found  : {n_rows}")

    if n_rows:
        print("\nRows per checkpoint file:")
        print(
            combined.loc[is_checkpoint, "source_file"]
            .value_counts()
            .to_string()
        )

    # --- Remove them ----------------------------------------------------
    combined = combined.loc[~is_checkpoint].reset_index(drop=True)
    print(f"\nShape after removing checkpoints: {combined.shape}")

    combined.to_csv(OUTPUT_FILE, index=False)
    print(f"\nSaved → {OUTPUT_FILE.resolve()}")


if __name__ == "__main__":
    main()
