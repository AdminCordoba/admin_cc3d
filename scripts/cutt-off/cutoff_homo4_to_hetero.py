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

OUT_THRESHOLDS = "homo_thresholds.csv"
OUT_PAIRS = "homo_vs_hetero_nclusters.csv"
OUT_SUMMARY = "summary_by_celltype_linkage.csv"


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

    threshold_rows, pair_rows = [], []
    for (h_folder, celltype, linkage), h_path in homo_files.items():
        dist, n_leaves = read_merge_distances(h_path)
        d_low, d_high = interval_for_k(dist, n_leaves, N_CLUSTERS)
        d_mid = (d_low + d_high) / 2
        tie = bool(np.isclose(d_low, d_high))
        if tie:
            print(f"  [WARN] {h_folder} {celltype} {linkage}: tied merges, "
                  f"exactly {N_CLUSTERS} clusters is not reachable")

        threshold_rows.append(dict(
            homo_folder=h_folder, celltype=celltype, linkage=linkage,
            n_leaves=n_leaves, d_low=d_low, d_high=d_high, d_mid=d_mid,
            tie=tie,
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
            ))

    thresholds = pd.DataFrame(threshold_rows)
    pairs = pd.DataFrame(pair_rows)

    summary = (
        pairs.groupby(["celltype", "linkage"])["hetero_k_at_mid"]
        .agg(n_pairs="count", mean="mean", median="median", min="min", max="max")
        .reset_index()
    )

    thresholds.to_csv(out_dir / OUT_THRESHOLDS, index=False)
    pairs.to_csv(out_dir / OUT_PAIRS, index=False)
    summary.to_csv(out_dir / OUT_SUMMARY, index=False)

    print(f"\nHetero clusters at the homo {N_CLUSTERS}-cluster distance (d_mid):")
    print(summary.to_string(index=False))
    print(f"\nSaved to {out_dir}")


if __name__ == "__main__":
    main()
