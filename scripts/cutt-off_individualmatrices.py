"""
Cuts every dendrogram (linkage CSV) into N_CLUSTERS clusters and exports a
summary CSV with one row per cluster. leaf_id and content (sim names) are only
listed for clusters with <= MAX_LISTED_SIMS sims (joined with ';').

Expected layout:
  ROOT/<matrices_individuales_global|matrices_individuales_grupos>/<hetero|homo>_11x11_<id>/
      dendrogram_<dimY>[_<A|B>]_<method>.csv
Usage:
  python cut_all_dendrograms.py [ROOT] [N_CLUSTERS]
"""
import re
import sys
from pathlib import Path

import pandas as pd
from scipy.cluster.hierarchy import fcluster

# ---------------- Config ----------------
ROOT = Path("/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison")
MOTHER_DIRS = ["matrices_individuales_global", "matrices_individuales_grupos"]
GLOBAL_DIR = "matrices_individuales_global"   # celltype = GLOBAL_CELLTYPE here
GLOBAL_CELLTYPE = "X"
MORPHOSPACE_PATTERN = re.compile(r"^(hetero|homo)_11x11_\d+$")  # skips resumen_* folders
FILE_PATTERN = re.compile(
    r"^dendrogram_(dim[01])_(?:([AB])_)?(average|complete|single|ward|weighted)\.csv$"
)  # does not match dendrogram_order_*.csv
N_CLUSTERS = 12
MAX_LISTED_SIMS = 1331        # larger clusters: leaf_id/content left empty
LIST_SEP = ";"
OUT_NAME = "clusters_k{k}_summary_individuales.csv"
COLUMNS = ["dimension", "celltype", "linkage_method", "morphospace",
           "cutoff_lower", "cutoff_upper", "cluster", "nsimsincluster",
           "leaf_id", "content"]
# ----------------------------------------


def cut_one(csv_path, k):
    """Returns DataFrame (leaf_id, content, cluster, nsims) and the cut-off distance range."""
    df = pd.read_csv(csv_path)
    link = df[df.record_type == "linkage"].sort_values("step")
    Z = link[["node1", "node2", "distance", "cluster_size"]].to_numpy()
    lab = df[df.record_type == "label"].copy()
    lab["leaf_id"] = lab["leaf_id"].astype(int)
    lab = lab.sort_values("leaf_id")
    n = len(lab)
    if n < k or Z.shape[0] != n - 1:
        raise ValueError(f"{n} leaves / {Z.shape[0]} merges: cannot cut into {k}")

    cl = fcluster(Z, t=k, criterion="maxclust")
    if len(set(cl)) != k:  # tied merge heights can prevent exactly k clusters
        print(f"  [warning] {csv_path}: got {len(set(cl))} clusters instead of {k}")

    d = Z[:, 2]
    lower, upper = d[-k], d[-(k - 1)]   # cut falls between these two merge heights

    out = pd.DataFrame({"leaf_id": lab["leaf_id"].values,
                        "content": lab["label"].values, "raw": cl})
    sizes = out["raw"].value_counts()                      # cluster 1 = largest
    remap = {old: new for new, old in enumerate(sizes.index, start=1)}
    out["cluster"] = out["raw"].map(remap)
    out["nsimsincluster"] = out["raw"].map(sizes)
    return out.drop(columns="raw"), lower, upper


def main():
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT
    k = int(sys.argv[2]) if len(sys.argv) > 2 else N_CLUSTERS
    frames, n_files = [], 0

    for mother in MOTHER_DIRS:
        mother_path = root / mother
        if not mother_path.is_dir():
            print(f"  [warning] folder not found: {mother_path}")
            continue
        for morphospace_dir in sorted(p for p in mother_path.iterdir()
                                 if p.is_dir() and MORPHOSPACE_PATTERN.match(p.name)):
            for f in sorted(morphospace_dir.glob("dendrogram_*.csv")):
                m = FILE_PATTERN.match(f.name)
                if not m:
                    continue
                dim, cell, method = m.groups()
                celltype = GLOBAL_CELLTYPE if mother == GLOBAL_DIR else cell
                try:
                    res, lo, up = cut_one(f, k)
                except Exception as e:
                    print(f"  [error] {f}: {e}")
                    continue
                n_files += 1
                rows = []
                for c, g in res.groupby("cluster"):
                    small = len(g) <= MAX_LISTED_SIMS
                    rows.append({
                        "dimension": dim, "celltype": celltype,
                        "linkage_method": method, "morphospace": morphospace_dir.name,
                        "cutoff_lower": round(lo, 4), "cutoff_upper": round(up, 4),
                        "cluster": c, "nsimsincluster": len(g),
                        "leaf_id": LIST_SEP.join(map(str, g.leaf_id)) if small else "",
                        "content": LIST_SEP.join(g.content) if small else "",
                    })
                frames.append(pd.DataFrame(rows, columns=COLUMNS))

    if not frames:
        sys.exit("No dendrograms found. Check ROOT.")
    final = pd.concat(frames, ignore_index=True)
    out = root / OUT_NAME.format(k=k)
    final.to_csv(out, index=False)
    print(f"{n_files} dendrograms processed, {len(final)} rows (clusters) -> {out}")


if __name__ == "__main__":
    main()
