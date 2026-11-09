import re
from pathlib import Path
import pandas as pd

## Prepare same mean birth and death data for statistical tests
"""
Build a single combined dataframe from CSV files scattered across the
'rips' and 'rips_grupos' folder trees.

For every CSV whose filename ends in '_30500_centroides.csv'
(optionally followed by '_A' or '_B' before the extension), this script:

  1. Reads the csv (columns: 'dimension', 'birth', 'death').
  2. Adds 'adh_comb'   -> taken from the parent folder name
                          'same_mean_<adh_comb>' (e.g. '25_75_100').
  3. Adds 'sim_name'   -> the numeric part of the filename before
                          '_30500_centroides' (e.g. '25_75_100_81' or
                          '0.0_0.0_0.0_75.23_...').
  4. Adds 'celltype'   -> 'A' or 'B' if the filename ends with
                          '_centroides_A.csv' / '_centroides_B.csv',
                          otherwise 'X'.
  5. Adds 'morphospace_type' -> 'hetero' if every underscore-separated
                          token in sim_name is a float (contains '.'),
                          'homo' if every token is a plain integer,
                          otherwise 'mixed' (flagged for inspection).

Only folders matching 'same_mean_<num>_<num>_<num>' are used as the
source of adh_comb, and only files matching the target suffix are
picked up -- everything else is ignored.
"""

ROOT_DIRS = [Path('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/rips'), 
             Path('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/rips_grupos')]

# Matches: <sim_name>_30500_centroides[_A|_B].csv
FILENAME_RE = re.compile(r"^(?P<sim_name>.+)_30500_centroides(?:_(?P<celltype>[AB]))?\.csv$")

# Matches folder names like 'same_mean_25_75_100'
ADHCOMB_RE = re.compile(r"^same_mean_(?P<adh_comb>.+)$")


def classify_morphospace(sim_name: str) -> str:
    # Return 'hetero' if all tokens are floats, 'homo' if all are ints, otherwise 'mixed'.
    tokens = sim_name.split("_")
    all_float = all("." in t for t in tokens)
    all_int = all("." not in t for t in tokens)
    if all_float:
        return "hetero"
    elif all_int:
        return "homo"
    else:
        return "mixed"


def find_adh_comb(csv_path: Path) -> str | None:
    # Walk up from the csv file looking for a parent folder named 'same_mean_<...>' and return the trailing numeric portion.
    for parent in csv_path.parents:
        m = ADHCOMB_RE.match(parent.name)
        if m:
            return m.group("adh_comb")
    return None


def collect_rows():
    frames = []
    skipped_no_adh = []

    for root in ROOT_DIRS:
        if not root.exists():
            print(f"WARNING: root folder not found: {root}")
            continue

        for csv_path in root.rglob("*_30500_centroides*.csv"):
            fname_match = FILENAME_RE.match(csv_path.name)
            if not fname_match:
                # Doesn't match our exact target pattern -> ignore
                continue

            sim_name = fname_match.group("sim_name")
            celltype = fname_match.group("celltype") or "X"

            adh_comb = find_adh_comb(csv_path)
            if adh_comb is None:
                skipped_no_adh.append(str(csv_path))
                continue

            morphospace_type = classify_morphospace(sim_name)

            df = pd.read_csv(csv_path)
            df["adh_comb"] = adh_comb
            df["sim_name"] = sim_name
            df["celltype"] = celltype
            df["morphospace_type"] = morphospace_type

            frames.append(df)

    if skipped_no_adh:
        print(f"Note: {len(skipped_no_adh)} matching csv(s) had no 'same_mean_*' "
              f"ancestor folder and were skipped:")
        for p in skipped_no_adh[:10]:
            print(f"   {p}")
        if len(skipped_no_adh) > 10:
            print(f"   ... and {len(skipped_no_adh) - 10} more")

    if not frames:
        raise RuntimeError("No matching csv files were found under the given roots.")

    combined = pd.concat(frames, ignore_index=True)
    return combined


if __name__ == "__main__":
    combined_df = collect_rows()

    print(combined_df.shape)
    print(combined_df.head())

    # Flag anything unexpected
    mixed = combined_df[combined_df["morphospace_type"] == "mixed"]
    if not mixed.empty:
        print(f" WARNING: {mixed['sim_name'].nunique()} sim_name(s) classified as "
              f"'mixed' (contain both int- and float-style tokens):")
        print(mixed["sim_name"].unique())

    combined_df.to_csv("/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/birth_death.csv", index=False)
    print(" Saved combined dataframe to birth_death.csv")

