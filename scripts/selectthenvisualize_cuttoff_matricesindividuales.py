#!/usr/bin/env python3
"""
Select representative simulations from the k=6 clustering summary and render them.

Pipeline
--------
0. Keep only the morphospaces of the chosen type (default "homo"); all others (hetero) are discarded.
1. (optional) Filter rows by persistence dimension (dim0 / dim1) and/or cell type (X / A / B).
2. List ALL clusterings (any linkage_method) with >= MIN_SMALL_CLUSTERS clusters having
   nsimsincluster < MAX_NSIMS_SMALL, and save that list to a CSV.
   A "clustering" = one unique (dimension, celltype, linkage_method, morphospace),
   i.e. the 6 rows (one per cluster) of the summary table (individuales format: no `comb` column).
3. From that list keep only N_CLUSTERINGS clusterings (random with a fixed seed, or the first N).
   For every cluster of those clusterings take the FIRST filename of the `content` column
   (';'-separated). `content` is only filled for clusters with <= 25 sims; bigger clusters are skipped.
4. Render those files with the matplotlib/pyvista morphospace plot (same plot as visualization.py),
   one output folder per clustering, and write a manifest CSV.

Usage examples
--------------
    python select_and_visualize.py --dry-run                      # only select, do not render
    python select_and_visualize.py --dimension dim0 --celltype X  # apply the optional filters
    python select_and_visualize.py --linkage average              # (optional) restrict to one linkage
    python select_and_visualize.py --n-clusterings 5 --sample first --seed 1
"""

import argparse
import csv
import os
import re

import matplotlib
matplotlib.use("Agg")  # headless backend (HPC / no display)
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import LineCollection
import numpy as np
import pandas as pd

# =============================================================================
# CONFIG
# =============================================================================

# --- Paths -------------------------------------------------------------------
SUMMARY_CSV = "/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/clusters_k12_summary_individuales.csv"
# Folders searched for the VTKs (all are indexed together).
INPUT_DIRS = [
    "/home/adminc/Documents/admin_cc3d/Output/11x11_morphospaces/homo_morphospaces/"
]
OUTPUT_DIR = "/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/cutt-off_patterns/"
MANIFEST_NAME = "selected_files_manifest.csv"

# --- Step 0: morphospace type (applied BEFORE everything else) -----------------
MORPHOSPACE_TYPE = "homo"     # keep only morphospaces whose name starts with this ("homo" | "hetero" | None = all)

# --- Step 1: optional filters (None = keep everything) -------------------------
DIMENSION_FILTER = None   # None | "dim0" | "dim1"
CELLTYPE_FILTER = None    # None | "X" | "A" | "B"

# --- Step 2: qualifying-clustering rule ------------------------------------------
MAX_NSIMS_SMALL = 1331          # a cluster is "small" if nsimsincluster <= this
MIN_SMALL_CLUSTERS = 12        # a clustering qualifies if >= this many of its clusters are small
LINKAGE_FILTER = None         # None = all linkage methods (default); or e.g. "single" to restrict
QUALIFYING_LIST_NAME = "qualifying_clusterings.csv"

# --- Step 3: filename -> VTK mapping --------------------------------------------
# '<name>_centroides.csv', '<name>_centroides_A.csv', '<name>_centroides_B.csv' -> '<name>.vtk'
CENTROID_SUFFIX_REGEX = r"_centroides(_[AB])?\.csv$"
VTK_EXTENSION = ".vtk"
SEARCH_RECURSIVE = True       # look for the VTK anywhere under INPUT_DIRS
VTK_PREFIX = "sim_"           # '<stem>' -> 'sim_<stem>.vtk'

# --- Which clusterings to plot --------------------------------------------------
N_CLUSTERINGS = None             # number of clusterings (k=6 solutions) to plot; None = all qualifying
SAMPLE_MODE = "random"        # "random" (reproducible via SEED) | "first" (first N in sorted order)
SEED = 0

# --- Step 4: plotting -----------------------------------------------------------
MAX_FILES = None              # safety cap on the number of figures (None = no cap)
FIG_SIZE = (12, 12)
DPI = 300
BOUNDARY_LINEWIDTH = 0.5
SKIP_EXISTING = True          # do not re-render PNGs that already exist
FILENAME_EXTENSION = ".csv"   # tokens ending with this are treated as filenames
CONTENT_SEP = ";"             # separator inside the `content` / `leaf_id` columns

# Homo VTKs have only 2 cell types (a, b).
CELL_TYPE_COLORS = {
    0: "#ffffff",  # medium
    1: "#dc267f",  # a - pink
    2: "#ffb000",  # b - yellow
}
CELL_TYPE_LABELS = {1: "a", 2: "b"}

# # Hetero VTKs have 4 cell types (a1, a2, b1, b2).
# CELL_TYPE_COLORS = {
#     0: "#ffffff",  # medium
#     1: "#dc267f",  # a1 - pink
#     2: "#ef7ea8",  # a2 - pale pink
#     3: "#ffb000",  # b1 - yellow
#     4: "#ffe284",  # b2 - pale yellow
# }
# CELL_TYPE_LABELS = {1: "a1", 2: "a2", 3: "b1", 4: "b2"}

# One clustering = one unique combination of these (the individuales CSV has no `comb` column).
CLUSTERING_KEYS = ["dimension", "celltype", "linkage_method", "morphospace"]


# =============================================================================
# STEP 0 - keep only the chosen morphospace type (homo)
# =============================================================================
def filter_morphospace_type(df, mtype=MORPHOSPACE_TYPE):
    if mtype is None:
        return df
    return df[df["morphospace"].str.startswith(mtype + "_")]


# =============================================================================
# STEP 1 - optional filters
# =============================================================================
def apply_filters(df, dimension=None, celltype=None):
    if dimension is not None:
        df = df[df["dimension"] == dimension]
    if celltype is not None:
        df = df[df["celltype"] == celltype]
    return df


# =============================================================================
# STEP 2 - list the qualifying clusterings
# =============================================================================
def qualifying_clusterings(df):
    """One row per clustering with the number of small clusters and a qualifies flag."""
    df = df.assign(is_small=df["nsimsincluster"] <= MAX_NSIMS_SMALL)
    per_clustering = (
        df.groupby(CLUSTERING_KEYS)["is_small"].sum().rename("n_small").reset_index()
    )
    per_clustering["qualifies"] = per_clustering["n_small"] >= MIN_SMALL_CLUSTERS
    return per_clustering


def report_qualifying(per_clustering):
    """Print how many clusterings qualify per linkage method (information only, no selection)."""
    summary = (
        per_clustering.groupby("linkage_method")["qualifies"]
        .agg(n_qualifying="sum", n_clusterings="count")
    )
    print(f"\nClusterings with >= {MIN_SMALL_CLUSTERS} clusters having <= {MAX_NSIMS_SMALL} sims:")
    print(summary.to_string())
    print(f"Total qualifying: {int(summary['n_qualifying'].sum())} of {int(summary['n_clusterings'].sum())}")


# =============================================================================
# STEP 3 - first filename of each cluster
# =============================================================================
def _first_filename(content):
    """First token ending in FILENAME_EXTENSION in a ';'-separated `content` cell ('' if none)."""
    for token in str(content).split(CONTENT_SEP):
        token = token.strip()
        if token.lower().endswith(FILENAME_EXTENSION):
            return token
    return ""


def load_clusters(path):
    """
    Read the individuales summary and return ONE ROW PER CLUSTER with `filename`.
    Columns: dimension, celltype, linkage_method, morphospace, cutoff_lower, cutoff_upper,
             cluster, nsimsincluster, leaf_id, content
    `content` / `leaf_id` hold ';'-separated values and are empty for clusters with > 25 sims.
    """
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    missing = set(CLUSTERING_KEYS + ["cluster", "nsimsincluster", "content"]) - set(df.columns)
    if missing:
        raise SystemExit(f"{path} is missing columns: {sorted(missing)}")
    df["cluster"] = df["cluster"].astype(int)
    df["nsimsincluster"] = df["nsimsincluster"].astype(int)
    df["filename"] = df["content"].map(_first_filename)
    return df.drop_duplicates(CLUSTERING_KEYS + ["cluster"]).reset_index(drop=True)


def list_qualifying(per_clustering, linkage=None):
    ok = per_clustering[per_clustering["qualifies"]]
    if linkage is not None:
        ok = ok[ok["linkage_method"] == linkage]
    return ok.sort_values(CLUSTERING_KEYS).reset_index(drop=True)


def pick_clusterings(qualifying, n, mode, seed):
    ok = qualifying[CLUSTERING_KEYS]
    if n is None or n >= len(ok):
        return ok
    if mode == "first":
        return ok.head(n)
    return ok.sample(n=n, random_state=seed).sort_values(CLUSTERING_KEYS).reset_index(drop=True)


def clustering_folder_name(row):
    return "_".join([row["dimension"], row["celltype"], row["linkage_method"], row["morphospace"]])


def centroid_name_to_vtk_name(filename):
    stem = re.sub(CENTROID_SUFFIX_REGEX, "", filename)
    return VTK_PREFIX + stem + VTK_EXTENSION


def index_vtk_files(roots, recursive=True):
    """{vtk basename: full path} over one or several root folders (first match wins)."""
    if isinstance(roots, str):
        roots = [roots]
    index = {}
    for root in roots:
        if not os.path.isdir(root):
            print(f"  [warning] VTK folder not found: {root}")
            continue
        walker = os.walk(root) if recursive else [(root, [], os.listdir(root))]
        for folder, _, files in walker:
            for f in files:
                if f.endswith(VTK_EXTENSION):
                    index.setdefault(f, os.path.join(folder, f))
    return index


# =============================================================================
# STEP 4 - plotting (same figure as visualization.py, boundaries vectorised)
# =============================================================================
def _hex_to_rgb(hex_color):
    h = hex_color.lstrip("#")
    return [int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4)]


def _boundary_segments(cell_ids):
    """Line segments between neighbouring pixels with different CellId."""
    # vertical line between (j, i) and (j+1, i)
    ys, xs = np.nonzero(cell_ids[:, :-1] != cell_ids[:, 1:])
    vert = np.stack([np.column_stack([xs + 0.5, ys - 0.5]),
                     np.column_stack([xs + 0.5, ys + 0.5])], axis=1)
    # horizontal line between (j, i) and (j, i+1)
    ys, xs = np.nonzero(cell_ids[:-1, :] != cell_ids[1:, :])
    horiz = np.stack([np.column_stack([xs - 0.5, ys + 0.5]),
                      np.column_stack([xs + 0.5, ys + 0.5])], axis=1)
    return np.concatenate([vert, horiz], axis=0)


def visualize_with_matplotlib(filepath):
    import pyvista as pv  # imported lazily so --dry-run works without it

    mesh = pv.read(filepath)
    dims = mesh.dimensions
    cell_types = np.asarray(mesh["CellType"]).reshape(dims[1], dims[0])
    cell_ids = np.asarray(mesh["CellId"]).reshape(dims[1], dims[0])

    rgb_image = np.zeros((dims[1], dims[0], 3))
    for cell_type, color in CELL_TYPE_COLORS.items():
        rgb_image[cell_types == cell_type] = _hex_to_rgb(color)

    fig, ax = plt.subplots(figsize=FIG_SIZE)
    ax.imshow(rgb_image, interpolation="nearest", origin="lower")
    ax.add_collection(LineCollection(_boundary_segments(cell_ids),
                                     colors="black", linewidths=BOUNDARY_LINEWIDTH))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(os.path.basename(filepath), fontsize=16, fontweight="bold")

    unique_types = np.unique(cell_types[cell_types > 0])
    legend_elements = [
        mpatches.Patch(facecolor=CELL_TYPE_COLORS.get(int(t), "#95a5a6"), edgecolor="black",
                       label=CELL_TYPE_LABELS.get(int(t), f"Type{int(t)}"))
        for t in unique_types
    ]
    ax.legend(handles=legend_elements, loc="upper right", fontsize=12)

    num_cells = len(np.unique(cell_ids[cell_ids > 0]))
    ax.text(0.02, 0.98, f"Number of cells: {num_cells}", transform=ax.transAxes, fontsize=10,
            verticalalignment="top", bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.5))

    plt.tight_layout()
    return fig, ax


# =============================================================================
# MAIN
# =============================================================================
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--csv", default=SUMMARY_CSV)
    p.add_argument("--input-dir", nargs="+", default=INPUT_DIRS, help="one or more folders with the VTKs")
    p.add_argument("--output-dir", default=OUTPUT_DIR)
    p.add_argument("--morphospace-type", choices=["homo", "hetero", "all"], default=MORPHOSPACE_TYPE or "all")
    p.add_argument("--dimension", choices=["dim0", "dim1"], default=DIMENSION_FILTER)
    p.add_argument("--celltype", choices=["X", "A", "B"], default=CELLTYPE_FILTER)
    p.add_argument("--linkage", default=LINKAGE_FILTER, help="optional: restrict to one linkage method")
    p.add_argument("--n-clusterings", type=int, default=N_CLUSTERINGS)
    p.add_argument("--sample", choices=["random", "first"], default=SAMPLE_MODE)
    p.add_argument("--seed", type=int, default=SEED)
    p.add_argument("--dry-run", action="store_true", help="select files and write manifest, no plots")
    args = p.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # 0. keep only homo morphospaces (before any other step)
    df = load_clusters(args.csv)
    n_all = len(df)
    df = filter_morphospace_type(df, None if args.morphospace_type == "all" else args.morphospace_type)
    print(f"Step 0 - morphospace type '{args.morphospace_type}': kept {len(df)} of {n_all} clusters "
          f"({df['morphospace'].nunique()} morphospaces)")

    # 1. optional filters (cluster-level table: one row per cluster)
    df = apply_filters(df, args.dimension, args.celltype)
    print(f"Clusters after filters (dimension={args.dimension}, celltype={args.celltype}): {len(df)}")
    if df.empty:
        raise SystemExit("Nothing left after filtering.")

    # 2. list ALL qualifying clusterings (any linkage method)
    per_clustering = qualifying_clusterings(df)
    report_qualifying(per_clustering)
    qualifying = list_qualifying(per_clustering, args.linkage)
    if qualifying.empty:
        raise SystemExit("No clustering satisfies the condition.")
    qual_path = os.path.join(args.output_dir, QUALIFYING_LIST_NAME)
    qualifying.to_csv(qual_path, index=False)
    print(f"-> {len(qualifying)} qualifying clusterings listed in {qual_path}")

    # 3. choose some of them, then the first filename of each of their clusters
    chosen = pick_clusterings(qualifying, args.n_clusterings, args.sample, args.seed)
    print(f"-> Plotting {len(chosen)} clustering(s) ({args.sample}, seed={args.seed})")
    selected = df.merge(chosen, on=CLUSTERING_KEYS, how="inner")

    vtk_index = index_vtk_files(args.input_dir, SEARCH_RECURSIVE)
    print(f"-> {len(vtk_index)} VTK files indexed")
    selected["vtk_name"] = selected["filename"].map(
        lambda f: centroid_name_to_vtk_name(f) if f else "")
    selected["vtk_path"] = selected["vtk_name"].map(vtk_index)
    selected["folder"] = selected.apply(
        lambda r: os.path.join(args.output_dir, clustering_folder_name(r)), axis=1)
    selected["png_path"] = selected.apply(
        lambda r: os.path.join(r["folder"], f"cluster{r['cluster']}_n{r['nsimsincluster']}_"
                               f"{r['vtk_name'].replace(VTK_EXTENSION, '.png')}")
        if r["vtk_name"] else "", axis=1)
    selected["status"] = np.where(
        selected["filename"] == "",
        np.where(selected["nsimsincluster"] >= MAX_NSIMS_SMALL,
                 "skipped_large_cluster", "no_filename_in_table"),  # 2nd one would signal a table problem
        np.where(selected["vtk_path"].isna(), "vtk_not_found", "pending"))
    selected = selected.sort_values(CLUSTERING_KEYS + ["cluster"]).reset_index(drop=True)

    print(selected["status"].value_counts().to_string())

    # 4. run the visualization (one folder per clustering)
    if not args.dry_run:
        for idx, row in selected[selected["status"] == "pending"].iterrows():
            os.makedirs(row["folder"], exist_ok=True)
            if SKIP_EXISTING and os.path.exists(row["png_path"]):
                selected.at[idx, "status"] = "exists"
                continue
            try:
                fig, _ = visualize_with_matplotlib(row["vtk_path"])
                fig.savefig(row["png_path"], dpi=DPI, bbox_inches="tight")
                plt.close(fig)
                selected.at[idx, "status"] = "rendered"
                print(f" Imagen guardada en: {row['png_path']}")
            except Exception as exc:  # keep going if one file is broken
                plt.close("all")
                selected.at[idx, "status"] = f"error: {exc}"
                print(f" ERROR {row['vtk_name']}: {exc}")

    manifest = os.path.join(args.output_dir, MANIFEST_NAME)
    selected.to_csv(manifest, index=False)
    print(f"\nManifest: {manifest}")


if __name__ == "__main__":
    main()
