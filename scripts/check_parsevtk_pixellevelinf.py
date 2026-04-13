import os
import re
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap

# =============================================================================
# CONFIGURATION — only edit these three lines
# =============================================================================
CSV_PATH  = '/home/adminc/Documents/admin_cc3d/Output/heritability_test/vis_check/vis_check_pixellevel.csv'
FILE_NAME = 'sim_80.16_61.38_77.08_34.16_71.16_46.48_72.83_24.31_31.83_25.95_53_30500.vtk'   # exact file name to plot
OUTPUT_DIR = os.path.dirname(CSV_PATH)    # plot saved next to the CSV
# =============================================================================

import pandas as pd

# --- Load only the rows for the chosen simulation ---
print(f"Loading data for: {FILE_NAME}")
df_full = pd.read_csv(CSV_PATH)
df = df_full[df_full['file_name'] == FILE_NAME].copy()

if df.empty:
    raise ValueError(f"No rows found for file_name='{FILE_NAME}'. "
                     f"Check the name matches exactly what is in the CSV.")

# --- Reconstruct 2D grid (z=0 slice, 100x100) ---
x = df['x'].values
y = df['y'].values
cell_type = df['cell_type'].values

nx = df['x'].max() + 1
ny = df['y'].max() + 1
grid = np.zeros((ny, nx), dtype=int)
grid[y, x] = cell_type

# --- Colour map — one colour per cell type ---
unique_types = sorted(df['cell_type'].unique())
n_types = len(unique_types)

# Colour palette: 0=background(white), 1=light blue, 2=coral, 3=green, 4=gold
base_colours = {
    0: '#FFFFFF',   # background / medium
    1: '#4CA3DD',   # cell type 1
    2: '#E8735A',   # cell type 2
    3: '#5DBB63',   # cell type 3
    4: '#F5C518',   # cell type 4
}
# Build a listed colourmap covering 0..max_type
max_type = max(unique_types)
colour_list = [base_colours.get(i, '#AAAAAA') for i in range(max_type + 1)]
cmap = ListedColormap(colour_list)

# --- Pull metadata for the plot title ---
row0 = df.iloc[0]
sim_type   = row0.get('sim_type', '')
adhesive   = row0.get('adhesiveness', '')
sim_id     = row0.get('sim_id', '')
generation = row0.get('generation', '')

title = (f"Simulation: {FILE_NAME}\n"
         f"Type: {sim_type}  |  Adhesiveness: {adhesive}  |  "
         f"ID: {sim_id}  |  Generation: {generation}")

# --- Plot ---
fig, ax = plt.subplots(figsize=(7, 7))

im = ax.imshow(
    grid,
    origin='lower',
    cmap=cmap,
    vmin=0,
    vmax=max_type,
    interpolation='nearest'
)

ax.set_title(title, fontsize=9, pad=10)
ax.set_xlabel('x')
ax.set_ylabel('y')

# Legend
type_labels = {
    0: 'Medium (0)',
    1: 'Cell type 1',
    2: 'Cell type 2',
    3: 'Cell type 3',
    4: 'Cell type 4',
}
patches = [
    mpatches.Patch(color=base_colours.get(t, '#AAAAAA'),
                   label=type_labels.get(t, f'Type {t}'),
                   linewidth=0.5,
                   edgecolor='grey')
    for t in unique_types
]
ax.legend(handles=patches, loc='upper right', fontsize=8,
          framealpha=0.9, title='Cell type')

plt.tight_layout()

out_name = FILE_NAME.replace('.vtk', '_celltype.png')
out_path = os.path.join(OUTPUT_DIR, out_name)
plt.savefig(out_path, dpi=150, bbox_inches='tight')
print(f"Plot saved to: {out_path}")
plt.show()
