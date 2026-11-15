"""
cutoff_homo4_to_hetero.py

For every homo_* folder, read dendrogram_<DIM>_<celltype>_<linkage>.csv,
find the distance interval in which the dendrogram has exactly N_CLUSTERS
clusters, and count how many clusters every hetero_* dendrogram of the same
celltype + linkage has at that same distance.

Cluster count at a cut distance t (criterion = 'distance', like scipy fcluster):
    n_clusters(t) = n_leaves - #(merges with distance <= t)
                  = 1 + #(merges with distance > t)
Valid for monotonic linkages (single, complete, average, weighted).

The homo dendrogram has exactly N_CLUSTERS clusters for t in [d_low, d_high):
    d_low  = distance of the merge that leaves N_CLUSTERS clusters
    d_high = distance of the next merge (leaves N_CLUSTERS - 1)
The hetero cluster count is reported at d_low, d_mid and just below d_high.

Mann-Whitney p-values at those distances are looked up in MW_CSV (output of
MannWhitney_separate_linkD.py). That table has one row per linkage_distance,
where the distances are the union of all merge distances of the 20
morphospaces, so the cluster counts (and the p-value) are constant between
consecutive grid points. The p-value at a distance t is therefore the row
with the largest linkage_distance <= t ("just below d_high" uses < d_high).
The MW dataset is matched as f"{celltype}-{DIMENSION}" (e.g. A-dim0), and the
linkage by name; linkages without MW results (e.g. weighted) get NaN.

Usage:
    python cutoff_homo4_to_hetero.py [BASE_DIR]
"""

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# ============================================================
# CONFIG
# ============================================================
BASE_DIR = Path(
    "/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/"
    "matrices_individuales_grupos"
)
DIMENSION = "dim0"
N_CLUSTERS = 8
HOMO_PREFIX = "homo_"
HETERO_PREFIX = "hetero_"
OUTPUT_SUBDIR = f"cutoff_homo{N_CLUSTERS}_en_hetero_{DIMENSION}"

FILE_PATTERN = f"dendrogram_{DIMENSION}_*.csv"
FILE_REGEX = re.compile(
    rf"^dendrogram_{DIMENSION}_(?P<celltype>[^_]+)_(?P<linkage>[^_]+)\.csv$"
)
RECORD_COL = "record_type"
LINKAGE_RECORD = "linkage"
LABEL_RECORD = "label"
DISTANCE_COL = "distance"

MW_CSV = Path(
    "/home/adminc/Documents/admin_cc3d/Figures/stats/2_separate_linkD/"
    "mw_separate_linkD_all_linkages.csv"
)

OUT_THRESHOLDS = "homo_thresholds.csv"
OUT_PAIRS = "homo_vs_hetero_nclusters.csv"
OUT_SUMMARY = "summary_by_celltype_linkage.csv"
OUT_PVAL_RANGE = "pval_range_by_celltype_linkage.csv"
P_COLS = ["p_at_low", "p_at_mid", "p_below_high"]


# ============================================================
# FUNCTIONS
# ============================================================
def read_merge_distances(csv_path):
    """Return (sorted merge distances, n_leaves) from a long-form dendrogram CSV."""
    df = pd.read_csv(csv_path, usecols=[RECORD_COL, DISTANCE_COL])
    dist = np.sort(
        df.loc[df[RECORD_COL] == LINKAGE_RECORD, DISTANCE_COL].to_numpy(float)
    )
    n_label_rows = int((df[RECORD_COL] == LABEL_RECORD).sum())
    n_leaves = len(dist) + 1
    if n_label_rows and n_label_rows != n_leaves:
        print(f"  [WARN] {csv_path}: {n_label_rows} labels vs {len(dist)} merges")
    return dist, n_leaves


def interval_for_k(sorted_dist, n_leaves, k):
    """Distance interval [d_low, d_high) where the dendrogram has exactly k clusters."""
    # after the first (n_leaves - k) merges there are k clusters
    d_low = sorted_dist[n_leaves - k - 1]
    d_high = sorted_dist[n_leaves - k]
    return d_low, d_high


def n_clusters_at(sorted_dist, t, inclusive=True):
    """Clusters at cut distance t. inclusive=False gives the count just below t."""
    side = "right" if inclusive else "left"
    n_merged = np.searchsorted(sorted_dist, t, side=side)
    return len(sorted_dist) + 1 - n_merged


def load_mw_tables(mw_csv):
    """{(linkage, dataset): (sorted distances, U_stat, p_value)} from the MW CSV."""
    mw = pd.read_csv(mw_csv, usecols=["linkage", "dataset", "linkage_distance",
                                      "U_stat", "p_value"])
    tables = {}
    for key, g in mw.groupby(["linkage", "dataset"]):
        g = g.sort_values("linkage_distance")
        tables[key] = (g["linkage_distance"].to_numpy(float),
                       g["U_stat"].to_numpy(float),
                       g["p_value"].to_numpy(float))
    return tables


def mw_at(table, t, inclusive=True):
    """(grid distance, U, p) of the MW row valid at cut distance t.

    inclusive=False gives the row valid just below t.
    Returns NaNs if there is no table or t lies before the first grid point.
    """
    nan = (np.nan, np.nan, np.nan)
    if table is None:
        return nan
    grid, u, p = table
    side = "right" if inclusive else "left"
    i = np.searchsorted(grid, t, side=side) - 1
    if i < 0:
        return nan
    return grid[i], u[i], p[i]


def pval_range_summary(thresholds):
    """Min/max p-value per celltype + linkage over all P_COLS pooled,
    plus a final 'all','all' row with the global range. NaNs are ignored."""
    long = (thresholds.melt(id_vars=["celltype", "linkage"],
                            value_vars=P_COLS, value_name="p")
            .dropna(subset=["p"]))
    rng = (long.groupby(["celltype", "linkage"])["p"]
           .agg(minpval="min", maxpval="max").reset_index())
    rng.loc[len(rng)] = ["all", "all", long["p"].min(), long["p"].max()]
    return rng


def collect_files(prefix):
    """{(folder, celltype, linkage): path} for every matching CSV."""
    files = {}
    for folder in sorted(p for p in BASE_DIR.iterdir()
                         if p.is_dir() and p.name.startswith(prefix)):
        for csv_path in sorted(folder.glob(FILE_PATTERN)):
            m = FILE_REGEX.match(csv_path.name)
            if m:
                files[(folder.name, m["celltype"], m["linkage"])] = csv_path
    return files


# ============================================================
# MAIN
# ============================================================
def main():
    global BASE_DIR
    if len(sys.argv) > 1:
        BASE_DIR = Path(sys.argv[1])

    out_dir = BASE_DIR / OUTPUT_SUBDIR
    out_dir.mkdir(exist_ok=True)

    homo_files = collect_files(HOMO_PREFIX)
    hetero_files = collect_files(HETERO_PREFIX)
    print(f"Homo dendrograms:   {len(homo_files)}")
    print(f"Hetero dendrograms: {len(hetero_files)}")

    hetero_dist = {key: read_merge_distances(p) for key, p in hetero_files.items()}

    mw_tables = load_mw_tables(MW_CSV)
    print(f"MW tables:          {len(mw_tables)} (linkage, dataset) pairs")
    missing_mw = set()

    threshold_rows, pair_rows = [], []
    for (h_folder, celltype, linkage), h_path in homo_files.items():
        dist, n_leaves = read_merge_distances(h_path)
        d_low, d_high = interval_for_k(dist, n_leaves, N_CLUSTERS)
        d_mid = (d_low + d_high) / 2
        tie = bool(np.isclose(d_low, d_high))
        if tie:
            print(f"  [WARN] {h_folder} {celltype} {linkage}: tied merges, "
                  f"exactly {N_CLUSTERS} clusters is not reachable")

        dataset = f"{celltype}-{DIMENSION}"
        mw_table = mw_tables.get((linkage, dataset))
        if mw_table is None:
            missing_mw.add((linkage, dataset))
        g_low, u_low, p_low = mw_at(mw_table, d_low)
        g_mid, u_mid, p_mid = mw_at(mw_table, d_mid)
        g_high, u_high, p_high = mw_at(mw_table, d_high, inclusive=False)
        if mw_table is not None and not np.isclose(g_low, d_low):
            print(f"  [WARN] {h_folder} {celltype} {linkage}: d_low={d_low} "
                  f"not on the MW grid (nearest lower {g_low})")

        threshold_rows.append(dict(
            homo_folder=h_folder, celltype=celltype, linkage=linkage,
            n_leaves=n_leaves, d_low=d_low, d_high=d_high, d_mid=d_mid,
            tie=tie, mw_dataset=dataset,
            mw_grid_d_low=g_low, U_at_low=u_low, p_at_low=p_low,
            mw_grid_d_mid=g_mid, U_at_mid=u_mid, p_at_mid=p_mid,
            mw_grid_below_high=g_high, U_below_high=u_high,
            p_below_high=p_high,
        ))

        for (e_folder, e_ct, e_lk), (e_dist, e_leaves) in hetero_dist.items():
            if (e_ct, e_lk) != (celltype, linkage):
                continue
            pair_rows.append(dict(
                homo_folder=h_folder, hetero_folder=e_folder,
                celltype=celltype, linkage=linkage,
                d_low=d_low, d_mid=d_mid, d_high=d_high,
                hetero_n_leaves=e_leaves,
                hetero_k_at_low=n_clusters_at(e_dist, d_low),
                hetero_k_at_mid=n_clusters_at(e_dist, d_mid),
                hetero_k_below_high=n_clusters_at(e_dist, d_high, inclusive=False),
                p_at_low=p_low, p_at_mid=p_mid, p_below_high=p_high,
            ))

    for linkage, dataset in sorted(missing_mw):
        print(f"  [WARN] no MW results for linkage={linkage}, dataset={dataset}")

    thresholds = pd.DataFrame(threshold_rows)
    pairs = pd.DataFrame(pair_rows)

    summary = (
        pairs.groupby(["celltype", "linkage"])["hetero_k_at_mid"]
        .agg(n_pairs="count", mean="mean", median="median", min="min", max="max")
        .reset_index()
    )
    p_summary = (
        thresholds.groupby(["celltype", "linkage"])["p_at_mid"]
        .agg(p_mid_median="median", p_mid_min="min", p_mid_max="max",
             n_p_le_0_05=lambda x: int((x <= 0.05).sum()))
        .reset_index()
    )
    summary = summary.merge(p_summary, on=["celltype", "linkage"], how="left")

    thresholds.to_csv(out_dir / OUT_THRESHOLDS, index=False)
    pairs.to_csv(out_dir / OUT_PAIRS, index=False)
    summary.to_csv(out_dir / OUT_SUMMARY, index=False)
    pval_range = pval_range_summary(thresholds)
    pval_range.to_csv(out_dir / OUT_PVAL_RANGE, index=False)

    print(f"\nHetero clusters and MW p-value at the homo {N_CLUSTERS}-cluster "
          f"distance (d_mid):")
    print(summary.to_string(index=False))
    print(f"\nMW p-value range ({', '.join(P_COLS)} pooled):")
    print(pval_range.to_string(index=False))
    print(f"\nSaved to {out_dir}")


if __name__ == "__main__":
    main()
