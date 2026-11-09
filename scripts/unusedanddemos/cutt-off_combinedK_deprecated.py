"""
Corta todos los dendrogramas (linkage CSV) en N_CLUSTERS clusters y exporta
un CSV resumen con una fila por cluster. Los leaf_id y nombres (content) de las
sims solo se listan para clusters con <= MAX_LISTED_SIMS sims (separados por ';').

Estructura esperada:
  ROOT/<dendrogramas_global|dendrogramas_grupos>/comb_<n>/<morfoespacio>/dendrogram_<dimY>[_<A|B>]_<metodo>.csv

Filtro opcional (MIN_HOMO_CLUSTERS): ademas del CSV completo, escribe un segundo CSV que
conserva solo los clusterings (un dendrograma cortado en k clusters) con al menos
MIN_HOMO_CLUSTERS clusters que CONTENGAN sims homogeneas (al menos MIN_HOMO_SIMS cada uno).
  Homogenea:   100_60_80_30500_centroides.csv   -> 4 campos numericos
  Heterogenea: 0.01_0.0_..._30500_centroides.csv -> 11 campos numericos
(tambien acepta sim_<...>.vtk y los sufijos _A / _B)

Uso:
  python cutt-off_combinedK.py [ROOT] [N_CLUSTERS] [MIN_HOMO_CLUSTERS]
"""
import re
import sys
from collections import Counter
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

# --- Filtro por sims homogeneas (None o 0 = desactivado) ---
MIN_HOMO_CLUSTERS = 4                   # minimo de clusters que contienen sims homogeneas
MIN_HOMO_SIMS = 1                       # sims homogeneas que debe tener un cluster para contarlo
N_FIELDS_HOMO = 4                       # campos numericos de una sim homogenea (heterogenea: 11)
SIM_NAME_STRIP = re.compile(r"^sim_|(_centroides(_[AB])?\.csv|\.vtk)$")
HOMO_FIRST_IN_LIST = True               # listar primero las sims homogeneas en cada cluster (la 1a es la que se grafica)
KEEP_ONLY_HOMO_ROWS = False             # True: solo las filas-cluster que cuentan; False: clustering completo
OUT_NAME_FILTERED = "clusters_k{k}_summary_homofirst.csv"
COLUMNS = ["dimension", "celltype", "linkage_method", "comb", "morphospace",
           "cutoff_lower", "cutoff_upper", "cluster", "nsimsincluster",
           "leaf_id", "content"]
# ----------------------------------------


def is_homogeneous(sim_name):
    """True si el nombre tiene N_FIELDS_HOMO campos numericos (p. ej. 100_60_80_30500)."""
    stem = SIM_NAME_STRIP.sub("", Path(sim_name.strip()).name)
    return len(stem.split("_")) == N_FIELDS_HOMO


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
    min_homo = int(sys.argv[3]) if len(sys.argv) > 3 else MIN_HOMO_CLUSTERS
    frames, frames_kept, n_files = [], [], 0
    homo_hist = Counter()               # n clusters con sims homogeneas -> n clusterings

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
                        is_h = g.content.map(is_homogeneous)
                        if HOMO_FIRST_IN_LIST:   # orden estable: leaf_id y content se reordenan juntos
                            g = g.iloc[(~is_h).to_numpy().argsort(kind="stable")]
                        rows.append({
                            "dimension": dim, "celltype": celltype,
                            "linkage_method": method, "comb": comb_dir.name,
                            "morphospace": morph_dir.name,
                            "cutoff_lower": round(lo, 4), "cutoff_upper": round(up, 4),
                            "cluster": c, "nsimsincluster": len(g),
                            "leaf_id": LIST_SEP.join(map(str, g.leaf_id)) if small else "",
                            "content": LIST_SEP.join(g.content) if small else "",
                            # el cluster cuenta si contiene >= MIN_HOMO_SIMS sims homogeneas
                            "_homo": int(is_h.sum()) >= MIN_HOMO_SIMS,
                        })
                    frames.append(pd.DataFrame(rows, columns=COLUMNS))  # '_homo' no es columna
                    n_homo = sum(r["_homo"] for r in rows)
                    homo_hist[n_homo] += 1
                    if min_homo and n_homo >= min_homo:
                        frames_kept.append(pd.DataFrame(
                            [r for r in rows if r["_homo"] or not KEEP_ONLY_HOMO_ROWS],
                            columns=COLUMNS))

    if not frames:
        sys.exit("No se encontró ningún dendrograma. Revisa ROOT.")
    final = pd.concat(frames, ignore_index=True)
    out = root / OUT_NAME.format(k=k)
    final.to_csv(out, index=False)
    print(f"{n_files} dendrogramas procesados, {len(final)} filas (clusters) -> {out}")

    if min_homo:
        print(f"Clusters con >= {MIN_HOMO_SIMS} sim(s) homogenea(s), por clustering (de {k}): "
              + ", ".join(f"{n}: {homo_hist[n]}" for n in sorted(homo_hist)))
        if not frames_kept:
            print(f"[aviso] ningun clustering tiene >= {min_homo} clusters con sims homogeneas; "
                  f"no se escribe CSV filtrado (prueba un MIN_HOMO_CLUSTERS menor)")
        else:
            kept = pd.concat(frames_kept, ignore_index=True)
            out_f = root / OUT_NAME_FILTERED.format(k=k)
            kept.to_csv(out_f, index=False)
            print(f"{len(frames_kept)}/{n_files} clusterings con >= {min_homo} clusters "
                  f"con sims homogeneas, {len(kept)} filas -> {out_f}")


if __name__ == "__main__":
    main()
