#!/usr/bin/env python3
"""
Corta cada dendrograma homogeneo en K clusters y grafica las simulaciones de cada cluster.

Estructura de salida:
    <OUT_DIR>/
        membership_k{K}.csv            <- registro COMPLETO: 1 fila por (clustering, simulacion)
        clusters_k{K}_summary.csv      <- 1 fila por (clustering, cluster): n total / n graficadas
        _figures/<morphospace>/sim_<stem>.png      <- cada simulacion se renderiza UNA sola vez
        <dim>_<celltype>_<linkage>_<morphospace>/  <- 1 carpeta por clustering (240)
            cluster_1_n1323/  cluster_2_n5/ ...    <- 1 carpeta por cluster
                sim_<stem>.png                     <- hardlink a _figures/ (archivo real)

Pasos:
    1. Localizar los dendrogram_*.csv de las carpetas homo_*
    2. Cortar en K clusters (fcluster, maxclust) y numerar clusters por tamano (1 = mas grande)
    3. Muestreo aleatorio (reproducible) en clusters grandes
    4. Resolver el .vtk de cada simulacion muestreada, solo dentro de la carpeta de SU morfoespacio
    5. Renderizar cada simulacion unica una vez y enlazarla en su carpeta de cluster

Uso:
    python plot_clusters_from_dendrograms.py --dry-run     # pasos 1-4, sin renderizar
    python plot_clusters_from_dendrograms.py               # todo
"""
import argparse
import os
import re
import shutil
import sys
import zlib
from math import ceil
from multiprocessing import Pool
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from scipy.cluster.hierarchy import fcluster

# =============================================================================
# CONFIG
# =============================================================================
# --- Rutas ---------------------------------------------------------------------
ROOT = Path("/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison")
MOTHER_DIRS = ["matrices_individuales_global", "matrices_individuales_grupos"]
GLOBAL_DIR = "matrices_individuales_global"   # aqui celltype = GLOBAL_CELLTYPE
GLOBAL_CELLTYPE = "X"
INPUT_DIRS = [
    Path("/home/adminc/Documents/admin_cc3d/Output/11x11_morphospaces/homo_morphospaces/"),
]
OUT_NAME = "clusters_k{k}_figures"            # carpeta de salida dentro de ROOT

# --- Seleccion de dendrogramas ---------------------------------------------------
MORPHOSPACE_PATTERN = re.compile(r"^homo_11x11_\d+$")   # SOLO homogeneos
FILE_PATTERN = re.compile(
    r"^dendrogram_(dim[01])_(?:([AB])_)?(average|complete|single|ward|weighted)\.csv$"
)
EXPECTED_CLUSTERINGS = 240                    # solo para avisar si no coincide

# --- Corte -----------------------------------------------------------------------
N_CLUSTERS = 6

# --- Muestreo --------------------------------------------------------------------
LARGE_CLUSTER_THRESHOLD = 200    # clusters con MAS de esto se submuestrean
SAMPLE_FRACTION = 0.25           # 0.10 / 0.25 / 0.30 ...
MIN_SAMPLE = 200                  # piso: nunca menos de esto en un cluster submuestreado
RANDOM_SEED = 42

# --- Mapeo etiqueta -> VTK -------------------------------------------------------
CENTROID_SUFFIX_REGEX = r"_centroides(_[AB])?\.csv$"
VTK_PREFIX = "sim_"
VTK_EXTENSION = ".vtk"
SEARCH_RECURSIVE = True

# --- Graficas --------------------------------------------------------------------
FIG_SIZE = (8, 8)
DPI = 100                        # ~19 KB por PNG (12x12 a 150 dpi: ~47 KB)
BOUNDARY_LINEWIDTH = 0.5
SKIP_EXISTING = True
LINK_MODE = "hardlink"           # "hardlink" (archivo real, 0 espacio extra) | "copy" | "symlink"
N_WORKERS = 4                    # procesos de render en paralelo
CACHE_DIRNAME = "_figures"

CELL_TYPE_COLORS = {0: "#ffffff", 1: "#dc267f", 2: "#ffb000"}   # medium, a, b
CELL_TYPE_LABELS = {1: "a", 2: "b"}

CLUSTERING_KEYS = ["dimension", "celltype", "linkage_method", "morphospace"]


# =============================================================================
# STEP 1-2: localizar y cortar
# =============================================================================
def collect_dendrograms(root):
    found = []
    for mother in MOTHER_DIRS:
        mother_path = root / mother
        if not mother_path.is_dir():
            print(f"  [warning] no existe: {mother_path}")
            continue
        for mdir in sorted(p for p in mother_path.iterdir()
                           if p.is_dir() and MORPHOSPACE_PATTERN.match(p.name)):
            for f in sorted(mdir.glob("dendrogram_*.csv")):
                m = FILE_PATTERN.match(f.name)
                if not m:
                    continue
                dim, cell, method = m.groups()
                found.append({
                    "path": f, "dimension": dim, "linkage_method": method,
                    "celltype": GLOBAL_CELLTYPE if mother == GLOBAL_DIR else cell,
                    "morphospace": mdir.name,
                })
    return found


def cut_one(csv_path, k):
    """DataFrame (leaf_id, label, cluster, nsimsincluster) + rango de distancias del corte."""
    df = pd.read_csv(csv_path)
    link = df[df.record_type == "linkage"].sort_values("step")
    Z = link[["node1", "node2", "distance", "cluster_size"]].to_numpy()
    lab = df[df.record_type == "label"].copy()
    lab["leaf_id"] = lab["leaf_id"].astype(int)
    lab = lab.sort_values("leaf_id")
    n = len(lab)
    if n < k or Z.shape[0] != n - 1:
        raise ValueError(f"{n} hojas / {Z.shape[0]} fusiones: no se puede cortar en {k}")

    raw = fcluster(Z, t=k, criterion="maxclust")
    if len(set(raw)) != k:
        print(f"  [warning] {csv_path}: {len(set(raw))} clusters en vez de {k} (empates)")

    d = Z[:, 2]
    lower, upper = d[-k], d[-(k - 1)]

    out = pd.DataFrame({"leaf_id": lab["leaf_id"].values,
                        "label": lab["label"].values, "raw": raw})
    # cluster 1 = el mas grande; empates se rompen por leaf_id minimo (determinista)
    stats = (out.groupby("raw").agg(n=("leaf_id", "size"), first=("leaf_id", "min"))
                .sort_values(["n", "first"], ascending=[False, True]))
    remap = {old: new for new, old in enumerate(stats.index, start=1)}
    out["cluster"] = out["raw"].map(remap)
    out["nsimsincluster"] = out["raw"].map(stats["n"])
    return out.drop(columns="raw"), lower, upper


def build_membership(root, k):
    files = collect_dendrograms(root)
    print(f"[1] {len(files)} dendrogramas encontrados "
          f"(esperados: {EXPECTED_CLUSTERINGS})")
    frames = []
    for info in files:
        try:
            res, lo, up = cut_one(info["path"], k)
        except Exception as e:
            print(f"  [error] {info['path']}: {e}")
            continue
        for key in CLUSTERING_KEYS:
            res[key] = info[key]
        res["cutoff_lower"], res["cutoff_upper"] = round(lo, 4), round(up, 4)
        frames.append(res)
    if not frames:
        sys.exit("No se encontraron dendrogramas. Revisa ROOT.")
    mem = pd.concat(frames, ignore_index=True)
    mem["sim"] = mem["label"].str.replace(CENTROID_SUFFIX_REGEX, "", regex=True)
    print(f"[2] cortados en k={k}: {mem[CLUSTERING_KEYS].drop_duplicates().shape[0]} clusterings, "
          f"{len(mem)} filas")
    return mem


# =============================================================================
# STEP 3: muestreo
# =============================================================================
def clustering_id(row):
    return "_".join(str(row[c]) for c in CLUSTERING_KEYS)


def add_sampling(mem):
    mem["clustering_id"] = mem[CLUSTERING_KEYS].astype(str).agg("_".join, axis=1)
    mem["sampled"] = True
    big = mem["nsimsincluster"] > LARGE_CLUSTER_THRESHOLD
    for (cid, cl), idx in mem[big].groupby(["clustering_id", "cluster"]).groups.items():
        n_keep = max(MIN_SAMPLE, ceil(len(idx) * SAMPLE_FRACTION))
        rng = np.random.default_rng([RANDOM_SEED, zlib.crc32(f"{cid}|{cl}".encode())])
        keep = set(rng.choice(np.asarray(idx), size=min(n_keep, len(idx)), replace=False))
        mem.loc[idx, "sampled"] = [i in keep for i in idx]
    print(f"[3] muestreo: {int(mem['sampled'].sum())} de {len(mem)} simulaciones a graficar "
          f"(umbral >{LARGE_CLUSTER_THRESHOLD}, fraccion {SAMPLE_FRACTION})")
    return mem


# =============================================================================
# STEP 4: resolver VTKs
# =============================================================================
def index_vtks(dirs):
    """{(morphospace, nombre_vtk): ruta}. El morfoespacio es la carpeta que contiene el VTK."""
    idx, dup = {}, 0
    for d in dirs:
        it = d.rglob(f"*{VTK_EXTENSION}") if SEARCH_RECURSIVE else d.glob(f"*{VTK_EXTENSION}")
        for p in it:
            key = (p.parent.name, p.name)
            dup += key in idx
            idx[key] = p
    print(f"[4] {len(idx)} VTKs indexados en {len({m for m, _ in idx})} morfoespacios "
          f"({dup} duplicados ignorados)")
    return idx


def resolve_vtk(idx, morphospace, sim):
    """El VTK debe pertenecer al morfoespacio del dendrograma; nunca se busca en otro."""
    return idx.get((morphospace, f"{VTK_PREFIX}{sim}{VTK_EXTENSION}"))


def add_vtk_paths(mem):
    idx = index_vtks(INPUT_DIRS)
    pairs = mem.loc[mem["sampled"], ["morphospace", "sim"]].drop_duplicates()
    lookup = {(m, s): resolve_vtk(idx, m, s) for m, s in pairs.itertuples(index=False)}
    mem["vtk_path"] = [lookup.get((m, s)) if smp else None
                       for m, s, smp in zip(mem["morphospace"], mem["sim"], mem["sampled"])]
    missing = [k for k, v in lookup.items() if v is None]
    print(f"    {len(lookup)} simulaciones unicas a renderizar, {len(missing)} sin VTK en su morfoespacio")
    if missing:
        print("    ejemplos sin VTK:", missing[:5])
    return mem


# =============================================================================
# STEP 5: render
# =============================================================================
def _hex_to_rgb(hex_color):
    h = hex_color.lstrip("#")
    return [int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4)]


def _boundary_segments(cell_ids):
    ys, xs = np.nonzero(cell_ids[:, :-1] != cell_ids[:, 1:])
    vert = np.stack([np.column_stack([xs + 0.5, ys - 0.5]),
                     np.column_stack([xs + 0.5, ys + 0.5])], axis=1)
    ys, xs = np.nonzero(cell_ids[:-1, :] != cell_ids[1:, :])
    horiz = np.stack([np.column_stack([xs - 0.5, ys + 0.5]),
                      np.column_stack([xs + 0.5, ys + 0.5])], axis=1)
    return np.concatenate([vert, horiz], axis=0)


def render_one(task):
    vtk_path, png_path = task
    if SKIP_EXISTING and Path(png_path).exists():
        return png_path, "skipped"
    try:
        import pyvista as pv
        mesh = pv.read(str(vtk_path))
        dims = mesh.dimensions
        cell_types = np.asarray(mesh["CellType"]).reshape(dims[1], dims[0])
        cell_ids = np.asarray(mesh["CellId"]).reshape(dims[1], dims[0])

        rgb = np.zeros((dims[1], dims[0], 3))
        for ct, color in CELL_TYPE_COLORS.items():
            rgb[cell_types == ct] = _hex_to_rgb(color)

        fig, ax = plt.subplots(figsize=FIG_SIZE)
        ax.imshow(rgb, interpolation="nearest", origin="lower")
        ax.add_collection(LineCollection(_boundary_segments(cell_ids),
                                         colors="black", linewidths=BOUNDARY_LINEWIDTH))
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(os.path.basename(vtk_path), fontsize=16, fontweight="bold")

        handles = [mpatches.Patch(facecolor=CELL_TYPE_COLORS.get(int(t), "#95a5a6"),
                                  edgecolor="black",
                                  label=CELL_TYPE_LABELS.get(int(t), f"Type{int(t)}"))
                   for t in np.unique(cell_types[cell_types > 0])]
        ax.legend(handles=handles, loc="upper right", fontsize=12)
        n_cells = len(np.unique(cell_ids[cell_ids > 0]))
        ax.text(0.02, 0.98, f"Number of cells: {n_cells}", transform=ax.transAxes,
                fontsize=10, verticalalignment="top",
                bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.5))
        plt.tight_layout()
        Path(png_path).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(png_path, dpi=DPI)
        plt.close(fig)
        return png_path, "ok"
    except Exception as e:
        plt.close("all")
        return png_path, f"error: {e}"


def place_file(src, dest):
    """Hardlink = archivo real para el explorador de archivos, sin duplicar espacio en disco."""
    if LINK_MODE == "symlink":
        os.symlink(os.path.relpath(src, start=dest.parent), dest)
    elif LINK_MODE == "hardlink":
        try:
            os.link(src, dest)
        except OSError:   # otro sistema de archivos, etc.
            shutil.copy2(src, dest)
    else:
        shutil.copy2(src, dest)


def render_and_link(mem, out_dir):
    todo = mem[mem["sampled"] & mem["vtk_path"].notna()].copy()
    todo["cache_png"] = [out_dir / CACHE_DIRNAME / m / f"{VTK_PREFIX}{s}.png"
                         for m, s in zip(todo["morphospace"], todo["sim"])]

    uniq = todo.drop_duplicates("cache_png")
    tasks = list(zip(uniq["vtk_path"], uniq["cache_png"]))
    print(f"[5] renderizando {len(tasks)} figuras unicas con {N_WORKERS} procesos...")
    status = {}
    with Pool(N_WORKERS) as pool:
        for i, (png, st) in enumerate(pool.imap_unordered(render_one, tasks, chunksize=4), 1):
            status[str(png)] = st
            if i % 200 == 0 or i == len(tasks):
                print(f"    {i}/{len(tasks)}")
    errors = {p: s for p, s in status.items() if s.startswith("error")}
    if errors:
        print(f"  [warning] {len(errors)} figuras fallaron, p. ej.: {next(iter(errors.items()))}")

    n_links = 0
    for row in todo.itertuples():
        if str(row.cache_png) in errors or not Path(row.cache_png).exists():
            continue
        cdir = out_dir / row.clustering_id / f"cluster_{row.cluster}_n{row.nsimsincluster}"
        cdir.mkdir(parents=True, exist_ok=True)
        dest = cdir / Path(row.cache_png).name
        if dest.exists() or dest.is_symlink():
            continue
        place_file(row.cache_png, dest)
        n_links += 1
    print(f"    {n_links} figuras colocadas en carpetas de cluster")


# =============================================================================
# MAIN
# =============================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--k", type=int, default=N_CLUSTERS)
    ap.add_argument("--dry-run", action="store_true", help="pasos 1-4, sin renderizar")
    args = ap.parse_args()

    out_dir = args.root / OUT_NAME.format(k=args.k)
    out_dir.mkdir(parents=True, exist_ok=True)

    mem = build_membership(args.root, args.k)
    mem = add_sampling(mem)
    mem = add_vtk_paths(mem)

    cols = CLUSTERING_KEYS + ["cutoff_lower", "cutoff_upper", "cluster", "nsimsincluster",
                              "leaf_id", "sim", "sampled"]
    mem["vtk_found"] = mem["vtk_path"].notna()
    mem[cols + ["vtk_found"]].to_csv(out_dir / f"membership_k{args.k}.csv", index=False)
    summ = (mem.groupby(CLUSTERING_KEYS + ["cutoff_lower", "cutoff_upper", "cluster"])
               .agg(nsimsincluster=("sim", "size"), nsampled=("sampled", "sum"),
                    nvtk_found=("vtk_found", "sum")).reset_index())
    summ.to_csv(out_dir / f"clusters_k{args.k}_summary.csv", index=False)
    print(f"    registro -> {out_dir}/membership_k{args.k}.csv")

    if args.dry_run:
        print("Dry-run terminado: no se renderizo nada.")
        return
    render_and_link(mem, out_dir)


if __name__ == "__main__":
    main()
