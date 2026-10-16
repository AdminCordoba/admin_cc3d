"""
Corta todos los dendrogramas (linkage CSV) en N_CLUSTERS clusters y exporta
un CSV resumen con una fila por cluster. Los leaf_id y nombres (content) de las
sims solo se listan para clusters con <= MAX_LISTED_SIMS sims (separados por ';').

Estructura esperada:
  ROOT/<dendrogramas_global|dendrogramas_grupos>/comb_<n>/<morfoespacio>/dendrogram_<dimY>[_<A|B>]_<metodo>.csv
Uso:
  python cut_all_dendrograms.py [ROOT] [N_CLUSTERS]
"""
import re
import sys
from pathlib import Path

import pandas as pd
from scipy.cluster.hierarchy import fcluster

# ---------------- Config ----------------
ROOT = Path("/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/combined_K")
MOTHER_DIRS = ["dendrogramas_global", "dendrogramas_grupos"]
GLOBAL_DIR = "dendrogramas_global"      # en esta carpeta celltype = GLOBAL_CELLTYPE
GLOBAL_CELLTYPE = "X"
COMB_PATTERN = re.compile(r"^comb_(\d+)$")
FILE_PATTERN = re.compile(
    r"^dendrogram_(dim[01])_(?:([AB])_)?(average|complete|single|ward|weighted)\.csv$"
)  # no coincide con dendrogram_order_*.csv
N_CLUSTERS = 4
MAX_LISTED_SIMS = 2662                    # clusters más grandes: leaf_id/content quedan vacíos
LIST_SEP = ";"
OUT_NAME = "clusters_k{k}_summary.csv"
COLUMNS = ["dimension", "celltype", "linkage_method", "comb", "morphospace",
           "cutoff_lower", "cutoff_upper", "cluster", "nsimsincluster",
           "leaf_id", "content"]
# ----------------------------------------


def cut_one(csv_path, k):
    """Devuelve DataFrame (leaf_id, content, cluster, nsims) y el rango de distancias de corte."""
    df = pd.read_csv(csv_path)
    link = df[df.record_type == "linkage"].sort_values("step")
    Z = link[["node1", "node2", "distance", "cluster_size"]].to_numpy()
    lab = df[df.record_type == "label"].copy()
    lab["leaf_id"] = lab["leaf_id"].astype(int)
    lab = lab.sort_values("leaf_id")
    n = len(lab)
    if n < k or Z.shape[0] != n - 1:
        raise ValueError(f"{n} hojas / {Z.shape[0]} fusiones: no se puede cortar en {k}")

    cl = fcluster(Z, t=k, criterion="maxclust")
    if len(set(cl)) != k:  # empates de distancia pueden impedir exactamente k
        print(f"  [aviso] {csv_path.name}: se obtuvieron {len(set(cl))} clusters en vez de {k}")

    d = Z[:, 2]
    lower, upper = d[-k], d[-(k - 1)]   # corte entre fusión k-ésima y (k-1)-ésima más altas

    out = pd.DataFrame({"leaf_id": lab["leaf_id"].values,
                        "content": lab["label"].values, "raw": cl})
    # renumerar: cluster 1 = el más grande (fcluster numera arbitrariamente)
    sizes = out["raw"].value_counts()
    remap = {old: new for new, old in enumerate(sizes.index, start=1)}
    out["cluster"] = out["raw"].map(remap)
    out["nsimsincluster"] = out["raw"].map(sizes)
    return out.drop(columns="raw"), lower, upper


def main():
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT
    k = int(sys.argv[2]) if len(sys.argv) > 2 else N_CLUSTERS
    frames, n_files = [], 0

    for mother in MOTHER_DIRS:
        for comb_dir in sorted((root / mother).glob("comb_*"),
                               key=lambda p: int(COMB_PATTERN.match(p.name).group(1))
                               if COMB_PATTERN.match(p.name) else 10**9):
            if not (comb_dir.is_dir() and COMB_PATTERN.match(comb_dir.name)):
                continue
            for morph_dir in sorted(p for p in comb_dir.iterdir() if p.is_dir()):
                for f in sorted(morph_dir.glob("dendrogram_*.csv")):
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
                            "linkage_method": method, "comb": comb_dir.name,
                            "morphospace": morph_dir.name,
                            "cutoff_lower": round(lo, 4), "cutoff_upper": round(up, 4),
                            "cluster": c, "nsimsincluster": len(g),
                            "leaf_id": LIST_SEP.join(map(str, g.leaf_id)) if small else "",
                            "content": LIST_SEP.join(g.content) if small else "",
                        })
                    frames.append(pd.DataFrame(rows, columns=COLUMNS))

    if not frames:
        sys.exit("No se encontró ningún dendrograma. Revisa ROOT.")
    final = pd.concat(frames, ignore_index=True)
    out = root / OUT_NAME.format(k=k)
    final.to_csv(out, index=False)
    print(f"{n_files} dendrogramas procesados, {len(final)} filas (clusters) -> {out}")


if __name__ == "__main__":
    main()
