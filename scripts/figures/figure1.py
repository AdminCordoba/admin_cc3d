"""
Figure 1.

Layout (rows top to bottom):
    row 1:  a (schematic, PNG)           | b (K vs clusters) | c (hetero/homo ratio)
    row 2:  d (4 homogeneous sims, 2x2)  | e (6 heterogeneous sims, 2x3)
    row 3:  f (4 homogeneous sims, 2x2)  | g (12 heterogeneous sims, 3x4)

Panels e and g pick, at random (seeded, so reproducible), one clustering from the
hetero cut-off output, then N random clusters from it, then one random simulation
per cluster. The selection is printed and written to <OUTPUT_BASENAME>_selection.csv.

Run with the pyvista environment:
    /home/adminc/anaconda3/envs/pyvista_env/bin/python scripts/figures/figure1.py
"""
import re
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import matplotlib as mpl
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.collections import LineCollection

# ===================== CONFIG =====================
# --- panel a: schematic image ---
# PNG or PDF. A PDF is rasterized with poppler's pdftoppm at A_PDF_RASTER_DPI
# (page is ~7 in wide and shown ~2.3 in wide, so 300 dpi gives ~900 dpi on the figure).
A_IMAGE_PATH = '/home/adminc/Documents/admin_cc3d/Figures/article_figures/fig1a.pdf'
A_PDF_RASTER_DPI = 300

# --- panel b and c: number of clusters along K ---
DATA_PATH = '/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/combined_K/combined_K.csv'
CELLTYPE = 'X'
DIM = 'dim0'
LINKAGE = 'average'


# --- panel d: homogeneous, one sim per cluster of a specific clustering ---
D_VTK_DIR = '/home/adminc/Documents/admin_cc3d/Output/11x11_morphospaces/homo_morphospaces/homo_11x11_040226'
D_VTK_FILES = {
    "d1": "sim_30_10_50_30500.vtk",
    "d2": "sim_1_90_100_30500.vtk",
    "d3": "sim_10_50_10_30500.vtk",
    "d4": "sim_50_50_50_30500.vtk"
}

# --- panel e: heterogeneous, random selection from the homo4 cut-off clusters ---
E_VTK_DIR = "/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/clusters_hetero_dcut_homo4_figures"
E_N_CLUSTERS = 6
E_SEED = 1

# --- panel f: homogeneous, one sim per cluster of a specific clustering ---
F_VTK_DIR = D_VTK_DIR
F_VTK_FILES = {
    "f7": "sim_60_70_70_30500.vtk",
    "f4": "sim_60_90_10_30500.vtk",
    "f3": "sim_80_60_10_30500.vtk",
    "f1": "sim_10_1_10_30500.vtk"
}

# --- panel g: heterogeneous, random selection from the homo8 cut-off clusters ---
G_VTK_DIR = "/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/clusters_hetero_dcut_homo8_figures"
G_N_CLUSTERS = 12
G_SEED = 3

# E_VTK_DIR / G_VTK_DIR hold the membership.csv of each cut; the VTKs themselves
# live in <HETERO_VTK_ROOT>/<morphospace>/sim_<sim>.vtk
HETERO_VTK_ROOT = Path('/home/adminc/Documents/admin_cc3d/Output/11x11_morphospaces/hetero_morphospaces')

# --- tile grids (rows, cols) ---
D_GRID = (2, 2)
E_GRID = (2, 3)
F_GRID = (2, 2)
G_GRID = (3, 4)

COLOR_HOMO = 'dodgerblue'
COLOR_HETERO = 'limegreen'
LABEL_HOMO = 'Homogeneous'
LABEL_HETERO = 'Heterogeneous'
COLOR_RATIO = 'darkorange'

# Cell-type colours (same as the cut-off render scripts)
HOMO_CELL_TYPE_COLORS = {0: "#ffffff", 1: "#dc267f", 2: "#ffb000"}
HOMO_CELL_TYPE_LABELS = {1: "a", 2: "b"}
HETERO_CELL_TYPE_COLORS = {0: "#ffffff", 1: "#dc267f", 2: "#ef7ea8", 3: "#ffb000", 4: "#ffe284"}
HETERO_CELL_TYPE_LABELS = {1: "a1", 2: "a2", 3: "b1", 4: "b2"}
BOUNDARY_LINEWIDTH = 0.15    # cell outlines inside each tile
TILE_FRAME_WIDTH = 0.4       # box around each tile
# Same crop window (lattice pixels, x and y) for every tile so relative tissue size is
# preserved. Tissue spans ~15-85 in all VTKs checked. None = show the full lattice.
TILE_CROP = (12, 88)
SHOW_TILE_CAPTIONS = False    # "C<n>" under each tile (cluster number)
TILE_CAPTION_SIZE = 6

# Physical size (inches). 7.2 in ≈ 183 mm, a typical two-column width.
FIG_WIDTH_IN = 7.2
FIG_HEIGHT_IN = 9.7
ROW_HEIGHT_RATIOS = [2.4, 3.0, 3.0]   # row 1 (a-c), row 2 (d-e), row 3 (f-g)
ROW1_WIDTH_RATIOS = [1, 1, 1]         # a, b, c
ROW2_WIDTH_RATIOS = [D_GRID[1], E_GRID[1]]   # keeps tiles the same size within the row
ROW3_WIDTH_RATIOS = ROW2_WIDTH_RATIOS   # f as wide as d -> same tile size

FONT_FAMILY = ['Arial', 'Helvetica', 'DejaVu Sans']  # first available
FONT_SIZE = 8
TITLE_SIZE = 9
PANEL_LABEL_SIZE = 12

MARKER_SIZE = 10
MARKER_ALPHA = 1
EDGE_DARKEN = 0.6          # 1.0 = same as fill, lower = darker edge
MARKER_EDGE_WIDTH = 0.4

SHOW_REFERENCE_LINE = True  # horizontal line at ratio = 1 (hetero == homo)
REFERENCE_LINE_COLOR = 'gray'
REFERENCE_LINE_STYLE = '--'
REFERENCE_LINE_WIDTH = 0.8

LEGEND_MARKERSCALE = 1.5   # makes legend markers easier to see at small size

XLABEL = 'Bifurcation points (K)'
YLABEL_CLUSTERS = 'Number of clusters'
YLABEL_RATIO = 'Hetero/Homo ratio'

PANEL_LABEL_POS = (0.0, 1.0)   # in subfigure coordinates (top-left corner)

OUTPUT_DIR = Path('/home/adminc/Documents/admin_cc3d/Figures/article_figures')
OUTPUT_BASENAME = str(OUTPUT_DIR / 'figure1')
OUTPUT_FORMATS = ['pdf', 'svg', 'png']
PNG_DPI = 600
# ==================================================

mpl.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': FONT_FAMILY,
    'font.size': FONT_SIZE,
    'axes.titlesize': TITLE_SIZE,
    'axes.labelsize': FONT_SIZE,
    'axes.linewidth': 0.6,
    'xtick.major.width': 0.6,
    'ytick.major.width': 0.6,
    'legend.fontsize': FONT_SIZE,
    'pdf.fonttype': 42,      # editable text in PDF
    'ps.fonttype': 42,
    'svg.fonttype': 'none',  # editable text in SVG
})


def darken(color, factor=EDGE_DARKEN):
    """Return a darker shade of `color` by scaling its RGB channels."""
    r, g, b = mcolors.to_rgb(color)
    return (r * factor, g * factor, b * factor)


# =============================================================================
# panels b, c
# =============================================================================
def load_panel_data():
    df = pd.read_csv(DATA_PATH)
    return df.query("celltype == @CELLTYPE and dim == @DIM and linkage == @LINKAGE")


def compute_ratio(df):
    """hetero/homo quotient. Rows where clusters_homo == 0 become NaN (not plotted)."""
    return df['clusters_hetero'] / df['clusters_homo'].replace(0, np.nan)


def draw_Kvsclusters_panel(ax, df, title):
    for col, color, label in [('clusters_homo', COLOR_HOMO, LABEL_HOMO),
                              ('clusters_hetero', COLOR_HETERO, LABEL_HETERO)]:
        ax.scatter(df['K'], df[col], color=color, label=label,
                   s=MARKER_SIZE, alpha=MARKER_ALPHA,
                   edgecolor=darken(color), linewidth=MARKER_EDGE_WIDTH)
    ax.set_title(title)
    ax.set_xlabel(XLABEL)
    ax.set_ylabel(YLABEL_CLUSTERS)
    ax.grid(False)
    ax.legend(frameon=False, markerscale=LEGEND_MARKERSCALE, handletextpad=0.2,
              borderaxespad=0.2)


def draw_ratio_panel(ax, df, title):
    ax.scatter(df['K'], compute_ratio(df), color=COLOR_RATIO,
               s=MARKER_SIZE, alpha=MARKER_ALPHA,
               edgecolor=darken(COLOR_RATIO), linewidth=MARKER_EDGE_WIDTH)
    if SHOW_REFERENCE_LINE:
        ax.axhline(1, color=REFERENCE_LINE_COLOR, linestyle=REFERENCE_LINE_STYLE,
                   linewidth=REFERENCE_LINE_WIDTH, zorder=0)
    ax.set_title(title)
    ax.set_xlabel(XLABEL)
    ax.set_ylabel(YLABEL_RATIO)
    ax.grid(False)


def draw_image_panel(ax, image_path):
    """Show an image (PNG, or first page of a PDF) in `ax`, keeping its aspect ratio."""
    image_path = Path(image_path)
    if image_path.suffix.lower() == '.pdf':
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / 'page'
            subprocess.run(['pdftoppm', '-png', '-singlefile', '-r', str(A_PDF_RASTER_DPI),
                            str(image_path), str(out)], check=True)
            img = plt.imread(f'{out}.png')
    else:
        img = plt.imread(image_path)
    ax.imshow(img, interpolation='lanczos')
    ax.set_axis_off()


def add_panel_label(subfig, letter, pos=PANEL_LABEL_POS):
    subfig.text(*pos, letter, transform=subfig.transSubfigure,
                fontsize=PANEL_LABEL_SIZE, fontweight='bold', va='top', ha='left')


# =============================================================================
# render vtk into an axis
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


def draw_vtk(ax, vtk_path, cell_type_colors):
    """Render a 2D CC3D VTK lattice into `ax`: cell-type colours + cell outlines.
    Same rendering as the cut-off scripts, without title / legend / cell-count box."""
    import pyvista as pv
    mesh = pv.read(str(vtk_path))
    dims = mesh.dimensions
    cell_types = np.asarray(mesh["CellType"]).reshape(dims[1], dims[0])
    cell_ids = np.asarray(mesh["CellId"]).reshape(dims[1], dims[0])

    rgb = np.zeros((dims[1], dims[0], 3))
    for ct, color in cell_type_colors.items():
        rgb[cell_types == ct] = _hex_to_rgb(color)

    ax.imshow(rgb, interpolation="nearest", origin="lower")
    ax.add_collection(LineCollection(_boundary_segments(cell_ids),
                                     colors="black", linewidths=BOUNDARY_LINEWIDTH))
    lo, hi = TILE_CROP if TILE_CROP else (0, max(dims[0], dims[1]))
    ax.set_xlim(lo - 0.5, min(hi, dims[0]) - 0.5)
    ax.set_ylim(lo - 0.5, min(hi, dims[1]) - 0.5)
    ax.set_xticks([]); ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_linewidth(TILE_FRAME_WIDTH)


def draw_tile_grid(subfig, tiles, grid, cell_type_colors, title):
    """tiles: list of (vtk_path, caption). Fills a rows x cols grid row by row."""
    nrows, ncols = grid
    if len(tiles) > nrows * ncols:
        raise ValueError(f"{len(tiles)} tiles do not fit in a {nrows}x{ncols} grid")
    axes = np.atleast_1d(subfig.subplots(nrows, ncols)).ravel()
    for ax, (vtk_path, caption) in zip(axes, tiles):
        draw_vtk(ax, vtk_path, cell_type_colors)
        if SHOW_TILE_CAPTIONS and caption:
            ax.set_xlabel(caption, fontsize=TILE_CAPTION_SIZE, labelpad=1)
    for ax in axes[len(tiles):]:
        ax.set_axis_off()
    subfig.suptitle(title, fontsize=TITLE_SIZE)


# =============================================================================
# tile selection
# =============================================================================
def homo_tiles(vtk_dir, vtk_files):
    """Ordered by the number in the key (d1, d2, ...); caption = C<n>."""
    def num(key):
        return int(re.search(r"\d+", key).group())
    out = []
    for key in sorted(vtk_files, key=num):
        path = Path(vtk_dir) / vtk_files[key]
        if not path.exists():
            raise FileNotFoundError(path)
        out.append((path, f"C{num(key)}"))
    return out


def pick_hetero_tiles(cut_dir, n_clusters, seed, panel):
    """Random clustering with >= n_clusters clusters that have a VTK, then n_clusters
    random clusters from it, then one random simulation per cluster."""
    rng = np.random.default_rng(seed)
    mem = pd.read_csv(Path(cut_dir) / "membership.csv", dtype={"sim": str})
    mem = mem[mem["vtk_found"]]

    keys = ["dimension", "celltype", "linkage_method", "morphospace"]
    n_avail = mem.groupby(keys)["cluster"].nunique()
    eligible = n_avail[n_avail >= n_clusters].index
    if len(eligible) == 0:
        raise ValueError(f"No clustering in {cut_dir} has {n_clusters} clusters with VTKs")
    clustering = eligible[rng.integers(len(eligible))]
    sub = mem[(mem[keys] == pd.Series(clustering, index=keys)).all(axis=1)]

    clusters = np.sort(rng.choice(sub["cluster"].unique(), size=n_clusters, replace=False))
    rows = []
    for c in clusters:
        in_c = sub[sub["cluster"] == c]
        row = in_c.iloc[rng.integers(len(in_c))]
        vtk_path = HETERO_VTK_ROOT / row["morphospace"] / f"sim_{row['sim']}.vtk"
        if not vtk_path.exists():
            raise FileNotFoundError(vtk_path)
        rows.append({"panel": panel, **dict(zip(keys, clustering)),
                     "n_clusters_total": int(row["n_clusters"]),
                     "cluster": int(c), "nsimsincluster": int(row["nsimsincluster"]),
                     "sim": row["sim"], "vtk_path": str(vtk_path)})
    sel = pd.DataFrame(rows)
    tiles = [(Path(r.vtk_path), f"C{r.cluster}") for r in sel.itertuples()]
    return tiles, sel


def cell_type_legend(subfig, colors, labels):
    handles = [mpatches.Patch(facecolor=colors[t], edgecolor="black", linewidth=0.4, label=lab)
               for t, lab in labels.items()]
    subfig.legend(handles=handles, loc="outside lower center", ncol=len(handles),
                  frameon=False, handlelength=1.0, handleheight=1.0,
                  columnspacing=1.0, handletextpad=0.4)


# =============================================================================
def build_figure():
    fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN), layout='constrained')
    row1, row2, row3 = fig.subfigures(3, 1, height_ratios=ROW_HEIGHT_RATIOS)
    sf_a, sf_b, sf_c = row1.subfigures(1, 3, width_ratios=ROW1_WIDTH_RATIOS)
    sf_d, sf_e = row2.subfigures(1, 2, width_ratios=ROW2_WIDTH_RATIOS)
    sf_f, sf_g = row3.subfigures(1, 2, width_ratios=ROW3_WIDTH_RATIOS)

    df = load_panel_data()
    title = r'Complete aggregate, $H_0$'

    # a: schematic
    ax_a = sf_a.subplots()
    draw_image_panel(ax_a, A_IMAGE_PATH)
    add_panel_label(sf_a, 'a')

    ax_b = sf_b.subplots()
    draw_Kvsclusters_panel(ax_b, df, title)
    add_panel_label(sf_b, 'b')

    ax_c = sf_c.subplots()
    draw_ratio_panel(ax_c, df, title)
    add_panel_label(sf_c, 'c')

    # d, f: homogeneous
    draw_tile_grid(sf_d, homo_tiles(D_VTK_DIR, D_VTK_FILES), D_GRID,
                   HOMO_CELL_TYPE_COLORS, 'Homogeneous')
    add_panel_label(sf_d, 'd')
    draw_tile_grid(sf_f, homo_tiles(F_VTK_DIR, F_VTK_FILES), F_GRID,
                   HOMO_CELL_TYPE_COLORS, 'Homogeneous')
    add_panel_label(sf_f, 'f')
    cell_type_legend(sf_f, HOMO_CELL_TYPE_COLORS, HOMO_CELL_TYPE_LABELS)

    # e, g: heterogeneous (random selection)
    e_tiles, e_sel = pick_hetero_tiles(E_VTK_DIR, E_N_CLUSTERS, E_SEED, 'e')
    draw_tile_grid(sf_e, e_tiles, E_GRID, HETERO_CELL_TYPE_COLORS, 'Heterogeneous')
    add_panel_label(sf_e, 'e')
    g_tiles, g_sel = pick_hetero_tiles(G_VTK_DIR, G_N_CLUSTERS, G_SEED, 'g')
    draw_tile_grid(sf_g, g_tiles, G_GRID, HETERO_CELL_TYPE_COLORS, 'Heterogeneous')
    add_panel_label(sf_g, 'g')
    cell_type_legend(sf_g, HETERO_CELL_TYPE_COLORS, HETERO_CELL_TYPE_LABELS)

    return fig, pd.concat([e_sel, g_sel], ignore_index=True)


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, selection = build_figure()

    sel_path = f'{OUTPUT_BASENAME}_selection.csv'
    selection.to_csv(sel_path, index=False)
    with pd.option_context('display.width', 200, 'display.max_colwidth', 60):
        print(selection.drop(columns='vtk_path').to_string(index=False))
    print(f'Saved: {sel_path}')

    for fmt in OUTPUT_FORMATS:
        path = f'{OUTPUT_BASENAME}.{fmt}'
        fig.savefig(path, dpi=PNG_DPI if fmt == 'png' else None)
        print(f'Saved: {path}')
    plt.close(fig)
