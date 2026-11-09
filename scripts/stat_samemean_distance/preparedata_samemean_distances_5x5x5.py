import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.simplefilter(action="ignore", category=pd.errors.PerformanceWarning)

# =============================================================================
# CONFIG
# =============================================================================
BASE_DIR   = Path("/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/5x5x5")
DIR_ORIG   = BASE_DIR / "distancias_wasserstein"          # celltype X
DIR_GROUPS = BASE_DIR / "distancias_wasserstein_grupos"   # celltype A / B
OUTPUT_CSV = BASE_DIR / "matrix_distances.csv"

FOLDER_PATTERN = re.compile(r"^samemean_(.+)$")                       # -> adh_comb
FILE_PATTERN   = re.compile(r"^wasserstein_dim(?P<dim>[01])(?:_(?P<ct>[AB]))?\.csv$")
CELLTYPE_DEFAULT = "X"                                                # no _A/_B in filename

# Suffix of the simulation labels, e.g. '_30500_centroides' or '_30500_centroides_A'.
# Removed so that sim1/sim2 are comparable across celltypes (celltype has its own column).
SIM_SUFFIX_PATTERN = r"_\d+_centroides(?:_[AB])?$"

# Simulation label prefixes ('homo_1_1_1_100...', 'hetero_0.01_0.09_...')
PREFIX_HOMO, PREFIX_HETERO = "homo", "hetero"

# Expected celltypes per source directory (consistency check)
EXPECTED_CT = {DIR_ORIG: {"X"}, DIR_GROUPS: {"A", "B"}}
EXPECTED_COMBOS = 125   # 5 x 5 x 5

FINAL_COLS = ["adh_comb", "celltype", "sim1", "sim2", "comparison", "dimension", "distance"]


# =============================================================================
# HELPERS
# =============================================================================
def sim_kind(label):
    if label.startswith(PREFIX_HOMO + "_"):
        return "homo"
    if label.startswith(PREFIX_HETERO + "_"):
        return "hetero"
    raise ValueError(f"Unrecognised simulation label: {label}")


def load_lower_triangle(path):
    """Square symmetric matrix -> strict lower triangle in long format (sim1, sim2, distance)."""
    df = pd.read_csv(path, index_col=0)
    raw_idx, raw_cols = pd.Index(df.index), pd.Index(df.columns)
    if df.shape[0] != df.shape[1] or not raw_idx.equals(raw_cols):
        raise ValueError(f"Rows and columns do not match: {path}")

    labels = raw_idx.str.replace(SIM_SUFFIX_PATTERN, "", regex=True)
    if labels.has_duplicates:
        raise ValueError(f"Duplicated simulation labels after cleaning: {path}")

    r, c = np.tril_indices(len(labels), k=-1)
    return pd.DataFrame({
        "sim1": labels.values[r],
        "sim2": labels.values[c],
        "distance": df.to_numpy()[r, c],
    })


def load_file(path, adh_comb, celltype, dimension):
    df = load_lower_triangle(path)

    kinds = {s: sim_kind(s) for s in pd.unique(df[["sim1", "sim2"]].to_numpy().ravel())}
    k1, k2 = df["sim1"].map(kinds), df["sim2"].map(kinds)

    # homo always in sim1 for homo-hetero pairs
    swap = (k1 == "hetero") & (k2 == "homo")
    s1 = np.where(swap, df["sim2"], df["sim1"])
    s2 = np.where(swap, df["sim1"], df["sim2"])
    df["sim1"], df["sim2"] = s1, s2

    k1, k2 = df["sim1"].map(kinds), df["sim2"].map(kinds)
    df["comparison"] = np.select(
        [(k1 == "homo") & (k2 == "homo"), (k1 == "hetero") & (k2 == "hetero")],
        ["homo-homo", "hetero-hetero"],
        default="homo-hetero",
    )
    df["adh_comb"] = adh_comb
    df["celltype"] = celltype
    df["dimension"] = dimension
    return df[FINAL_COLS]


def pair_set(df):
    """Order-insensitive set of simulation pairs, for h0 vs h1 consistency check."""
    lo = np.where(df["sim1"] < df["sim2"], df["sim1"], df["sim2"])
    hi = np.where(df["sim1"] < df["sim2"], df["sim2"], df["sim1"])
    return set(zip(lo, hi))


# =============================================================================
# MAIN
# =============================================================================
def main():
    frames = {}   # (adh_comb, celltype) -> {dimension: df}

    for base_dir in (DIR_ORIG, DIR_GROUPS):
        for folder in sorted(p for p in base_dir.iterdir() if p.is_dir()):
            m_folder = FOLDER_PATTERN.match(folder.name)
            if not m_folder:
                continue
            adh_comb = m_folder.group(1)

            for csv_path in sorted(folder.glob("*.csv")):
                m_file = FILE_PATTERN.match(csv_path.name)
                if not m_file:
                    print(f"Warning: skipping unrecognised file {csv_path}")
                    continue
                dimension = f"h{m_file.group('dim')}"
                celltype = m_file.group("ct") or CELLTYPE_DEFAULT
                if celltype not in EXPECTED_CT[base_dir]:
                    print(f"Warning: celltype '{celltype}' unexpected in {base_dir.name}: {csv_path}")
                    continue

                df = load_file(csv_path, adh_comb, celltype, dimension)
                frames.setdefault((adh_comb, celltype), {})[dimension] = df
                print(f"Loaded: {folder.name}/{csv_path.name}  ({len(df)} rows)")

    if not frames:
        raise RuntimeError("No data loaded: check BASE_DIR and patterns.")

    # h0 / h1 must cover the same pairs of simulations for each (adh_comb, celltype)
    for key, dims in frames.items():
        if set(dims) != {"h0", "h1"}:
            print(f"Warning: {key} only has {sorted(dims)}")
        elif pair_set(dims["h0"]) != pair_set(dims["h1"]):
            print(f"Warning: {key} h0 and h1 do not cover the same simulation pairs")

    df_all = pd.concat([d for dims in frames.values() for d in dims.values()],
                       ignore_index=True)
    for col in ["adh_comb", "celltype", "comparison", "dimension"]:
        df_all[col] = df_all[col].astype("category")

    # --- Sanity checks ---
    print("\n=== Checks ===")
    print(f"Total rows: {len(df_all):,}")
    print(f"Duplicated rows (key): {df_all.duplicated(subset=FINAL_COLS[:-1]).sum()}")
    print(f"NaN distances: {df_all['distance'].isna().sum()}")
    print(f"Combos per celltype (expected {EXPECTED_COMBOS}):")
    print(df_all.groupby("celltype", observed=True)["adh_comb"].nunique())
    print("\nRows per celltype x comparison x dimension:")
    print(df_all.groupby(["celltype", "comparison", "dimension"], observed=True).size())

    print(df_all.head())
    df_all.to_csv(OUTPUT_CSV, index=False)
    print(f"\nSaved to {OUTPUT_CSV}")


if __name__ == "__main__":
    main()
