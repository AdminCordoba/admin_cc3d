#!/usr/bin/env python3
"""
Corta cada dendrograma heterogeneo a una DISTANCIA fija y grafica las simulaciones de cada cluster.

Distancia de corte (1 por celltype + linkage):
    media de d_mid en homo_thresholds.csv (salida de cutoff_homoN_to_hetero.py), es decir,
    la distancia media a la que los dendrogramas homogeneos tienen N clusters.
    Solo existe para dim0 y celltypes A/B -> solo matrices_individuales_grupos, dim0.

Estructura de salida:
    <OUT_DIR>/
        cut_distances.csv              <- distancia de corte usada por (celltype, linkage)
        membership.csv                 <- registro COMPLETO: 1 fila por (clustering, simulacion)
        clusters_summary.csv           <- 1 fila por (clustering, cluster): n total / n graficadas
        _figures/<morphospace>/sim_<stem>.png      <- cada simulacion se renderiza UNA sola vez
        <dim>_<celltype>_<linkage>_<morphospace>/  <- 1 carpeta por clustering (80)
            cluster_1_n812/  cluster_2_n301/ ...   <- 1 carpeta por cluster
                sim_<stem>.png                     <- hardlink a _figures/ (archivo real)

Pasos:
    1. Distancia de corte por (celltype, linkage) desde homo_thresholds.csv
    2. Localizar los dendrogram_dim0_<A|B>_<linkage>.csv de las carpetas hetero_*
    3. Cortar a esa distancia (fcluster, criterion="distance"); cluster 1 = el mas grande
    4. Muestreo aleatorio (reproducible) en clusters grandes
    5. Resolver el .vtk de cada simulacion muestreada, solo dentro de la carpeta de SU morfoespacio
    6. Renderizar cada simulacion unica una vez y enlazarla en su carpeta de cluster

Uso (entorno con pyvista):
    python plot_clusters_from_dendrograms_hetero_matricesindividuales.py --dry-run   # pasos 1-5
    python plot_clusters_from_dendrograms_hetero_matricesindividuales.py             # todo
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
DENDRO_DIR = ROOT / "matrices_individuales_grupos"
THRESHOLDS_CSV = ROOT / "cutoff_homo8_en_hetero_dim0" / "homo_thresholds.csv"
VTK_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/11x11_morphospaces/hetero_morphospaces")
OUT_DIR = ROOT / "clusters_hetero_dcut_homo8_figures"

# --- Seleccion de dendrogramas ---------------------------------------------------
MORPHOSPACE_PATTERN = re.compile(r"^hetero_11x11_\d+$")
FILE_PATTERN = re.compile(r"^dendrogram_(dim0)_([AB])_(average|complete|single|weighted)\.csv$")
EXPECTED_CLUSTERINGS = 80                     # 10 morfoespacios x 2 celltypes x 4 linkages

# --- Muestreo --------------------------------------------------------------------
LARGE_CLUSTER_THRESHOLD = 200    # clusters con MAS de esto se submuestrean
SAMPLE_FRACTION = 0.25
MIN_SAMPLE = 200                 # piso: nunca menos de esto en un cluster submuestreado
RANDOM_SEED = 42

# --- Mapeo etiqueta -> VTK -------------------------------------------------------
CENTROID_SUFFIX_REGEX = r"_centroides(_[AB])?\.csv$"
VTK_PREFIX = "sim_"
VTK_EXTENSION = ".vtk"

# --- Graficas --------------------------------------------------------------------
FIG_SIZE = (8, 8)
DPI = 100
TITLE_FONTSIZE = 9               # nombres hetero (10 parametros) son largos
BOUNDARY_LINEWIDTH = 0.5
SKIP_EXISTING = True
LINK_MODE = "hardlink"           # "hardlink" (archivo real, 0 espacio extra) | "copy" | "symlink"
N_WORKERS = 4
CACHE_DIRNAME = "_figures"

CELL_TYPE_COLORS = {0: "#ffffff", 1: "#dc267f", 2: "#ef7ea8", 3: "#ffb000", 4: "#ffe284"}
CELL_TYPE_LABELS = {1: "a1", 2: "a2", 3: "b1", 4: "b2"}

CLUSTERING_KEYS = ["dimension", "celltype", "linkage_method", "morphospace"]


# =============================================================================
# STEP 1-3: distancia de corte, localizar y cortar
# =============================================================================
def load_cut_distances(path):
    """{(celltype, linkage): media de d_mid} sobre los morfoespacios homogeneos."""
    thr = pd.read_csv(path)
    cut = (thr.groupby(["celltype", "linkage"])["d_mid"]
              .agg(cut_distance="mean", sd="std", n_homo="count").reset_index())
    print("[1] distancias de corte (media de d_mid homogeneo):")
    print(cut.round(3).to_string(index=False))
    return cut, {(r.celltype, r.linkage): r.cut_distance for r in cut.itertuples()}


def collect_dendrograms(dendro_dir):
    found = []
    for mdir in sorted(p for p in dendro_dir.iterdir()
                       if p.is_dir() and MORPHOSPACE_PATTERN.match(p.name)):
        for f in sorted(mdir.glob("dendrogram_*.csv")):
            m = FILE_PATTERN.match(f.name)
            if m:
                dim, cell, method = m.groups()
                found.append({"path": f, "dimension": dim, "celltype": cell,
                              "linkage_method": method, "morphospace": mdir.name})
    return found


def cut_one(csv_path, t):
    """DataFrame (leaf_id, label, cluster, nsimsincluster) cortando el dendrograma a distancia t."""
    df = pd.read_csv(csv_path)
    Z = (df[df.record_type == "linkage"].sort_values("step")
           [["node1", "node2", "distance", "cluster_size"]].to_numpy())
    lab = df[df.record_type == "label"].copy()
    lab["leaf_id"] = lab["leaf_id"].astype(int)
    lab = lab.sort_values("leaf_id")
    if Z.shape[0] != len(lab) - 1:
        raise ValueError(f"{len(lab)} hojas / {Z.shape[0]} fusiones")

    out = pd.DataFrame({"leaf_id": lab["leaf_id"].values, "label": lab["label"].values,
                        "raw": fcluster(Z, t=t, criterion="distance")})
    # cluster 1 = el mas grande; empates se rompen por leaf_id minimo (determinista)
    stats = (out.groupby("raw").agg(n=("leaf_id", "size"), first=("leaf_id", "min"))
                .sort_values(["n", "first"], ascending=[False, True]))
    remap = {old: new for new, old in enumerate(stats.index, start=1)}
    out["cluster"] = out["raw"].map(remap)
    out["nsimsincluster"] = out["raw"].map(stats["n"])
    out["n_clusters"] = len(stats)
    return out.drop(columns="raw")


def build_membership(cut_by_key):
    files = collect_dendrograms(DENDRO_DIR)
    print(f"[2] {len(files)} dendrogramas encontrados (esperados: {EXPECTED_CLUSTERINGS})")
    frames = []
    for info in files:
        t = cut_by_key.get((info["celltype"], info["linkage_method"]))
        if t is None:
            print(f"  [error] sin distancia de corte para {info['path'].name}")
            continue
        try:
            res = cut_one(info["path"], t)
        except Exception as e:
            print(f"  [error] {info['path']}: {e}")
            continue
        for key in CLUSTERING_KEYS:
            res[key] = info[key]
        res["cut_distance"] = round(t, 4)
        frames.append(res)
    if not frames:
        sys.exit("No se encontraron dendrogramas. Revisa DENDRO_DIR.")
    mem = pd.concat(frames, ignore_index=True)
    mem["sim"] = mem["label"].str.replace(CENTROID_SUFFIX_REGEX, "", regex=True)
    mem["clustering_id"] = mem[CLUSTERING_KEYS].astype(str).agg("_".join, axis=1)
    k = mem.drop_duplicates("clustering_id").groupby(["celltype", "linkage_method"])["n_clusters"]
    print(f"[3] cortados: {mem['clustering_id'].nunique()} clusterings, {len(mem)} filas. "
          f"Clusters por clustering:")
    print(k.agg(["mean", "min", "max"]).round(2).to_string())
    return mem


# =============================================================================
# STEP 4: muestreo
# =============================================================================
def add_sampling(mem):
    mem["sampled"] = True
    big = mem["nsimsincluster"] > LARGE_CLUSTER_THRESHOLD
    for (cid, cl), idx in mem[big].groupby(["clustering_id", "cluster"]).groups.items():
        n_keep = max(MIN_SAMPLE, ceil(len(idx) * SAMPLE_FRACTION))
        rng = np.random.default_rng([RANDOM_SEED, zlib.crc32(f"{cid}|{cl}".encode())])
        keep = set(rng.choice(np.asarray(idx), size=min(n_keep, len(idx)), replace=False))
        mem.loc[idx, "sampled"] = [i in keep for i in idx]
    print(f"[4] muestreo: {int(mem['sampled'].sum())} de {len(mem)} simulaciones a graficar "
          f"(umbral >{LARGE_CLUSTER_THRESHOLD}, fraccion {SAMPLE_FRACTION})")
    return mem


# =============================================================================
# STEP 5: resolver VTKs
# =============================================================================
def index_vtks(vtk_dir):
    """{(morphospace, nombre_vtk): ruta}. El morfoespacio es la carpeta que contiene el VTK."""
    idx = {(p.parent.name, p.name): p for p in vtk_dir.rglob(f"*{VTK_EXTENSION}")}
    print(f"[5] {len(idx)} VTKs indexados en {len({m for m, _ in idx})} carpetas")
    return idx


def add_vtk_paths(mem):
    idx = index_vtks(VTK_DIR)
    pairs = mem.loc[mem["sampled"], ["morphospace", "sim"]].drop_duplicates()
    # el VTK debe pertenecer al morfoespacio del dendrograma; nunca se busca en otro
    lookup = {(m, s): idx.get((m, f"{VTK_PREFIX}{s}{VTK_EXTENSION}"))
              for m, s in pairs.itertuples(index=False)}
    mem["vtk_path"] = [lookup.get((m, s)) if smp else None
                       for m, s, smp in zip(mem["morphospace"], mem["sim"], mem["sampled"])]
    missing = [k for k, v in lookup.items() if v is None]
    print(f"    {len(lookup)} simulaciones unicas a renderizar, {len(missing)} sin VTK en su morfoespacio")
    if missing:
        print("    ejemplos sin VTK:", missing[:5])
    return mem


# =============================================================================
# STEP 6: render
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
        ax.set_title(os.path.basename(vtk_path), fontsize=TITLE_FONTSIZE, fontweight="bold")

        handles = [mpatches.Patch(facecolor=CELL_TYPE_COLORS[int(t)], edgecolor="black",
                                  label=CELL_TYPE_LABELS[int(t)])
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
    print(f"[6] renderizando {len(tasks)} figuras unicas con {N_WORKERS} procesos...")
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
    ap.add_argument("--dry-run", action="store_true", help="pasos 1-5, sin renderizar")
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cut_table, cut_by_key = load_cut_distances(THRESHOLDS_CSV)
    cut_table.to_csv(OUT_DIR / "cut_distances.csv", index=False)

    mem = build_membership(cut_by_key)
    mem = add_sampling(mem)
    mem = add_vtk_paths(mem)

    mem["vtk_found"] = mem["vtk_path"].notna()
    cols = CLUSTERING_KEYS + ["cut_distance", "n_clusters", "cluster", "nsimsincluster",
                              "leaf_id", "sim", "sampled", "vtk_found"]
    mem[cols].to_csv(OUT_DIR / "membership.csv", index=False)
    summ = (mem.groupby(CLUSTERING_KEYS + ["cut_distance", "n_clusters", "cluster"])
               .agg(nsimsincluster=("sim", "size"), nsampled=("sampled", "sum"),
                    nvtk_found=("vtk_found", "sum")).reset_index())
    summ.to_csv(OUT_DIR / "clusters_summary.csv", index=False)
    print(f"    registro -> {OUT_DIR}/membership.csv")

    if args.dry_run:
        print("Dry-run terminado: no se renderizo nada.")
        return
    render_and_link(mem, OUT_DIR)


if __name__ == "__main__":
    main()
