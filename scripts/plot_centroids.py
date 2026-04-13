import os
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.ticker import MultipleLocator

# =============================================================================
# CONFIGURATION — only edit these three lines
# =============================================================================
CSV_PATH  = '/home/adminc/Documents/admin_cc3d/Output/heritability_test/vis_check/heritability_centroids_67_67_34.csv'
FILE_NAME = 'sim_80.16_61.38_77.08_34.16_71.16_46.48_72.83_24.31_31.83_25.95_53_30500.vtk'   # exact file name to plot
OUTPUT_DIR = os.path.dirname(CSV_PATH)    # plot saved next to the CSV
# =============================================================================

# --- Load only the rows for the chosen simulation ---
print(f"Loading centroid data for: {FILE_NAME}")
df_full = pd.read_csv(CSV_PATH)
df = df_full[df_full['file_name'] == FILE_NAME].copy()

if df.empty:
    raise ValueError(
        f"No rows found for file_name='{FILE_NAME}'.\n"
        f"Check that the name matches exactly what is in the CSV."
    )

# --- Colour palette: one distinct colour per cell type ---
palette = {
    1: '#4CA3DD',   # steel blue
    2: '#E8735A',   # coral
    3: '#5DBB63',   # sage green
    4: '#F5C518',   # amber
    5: '#A076C3',   # violet  (extra types, just in case)
    6: '#E87BB0',
}
type_labels = {
    1: 'Cell type 1',
    2: 'Cell type 2',
    3: 'Cell type 3',
    4: 'Cell type 4',
    5: 'Cell type 5',
    6: 'Cell type 6',
}

unique_types = sorted(df['cell_type'].unique())

# --- Pull metadata for the title ---
row0       = df.iloc[0]
sim_type   = row0.get('sim_type',     '')
adhesive   = row0.get('adhesiveness', '')
sim_id     = row0.get('sim_id',       '')
generation = row0.get('generation',   '')

# --- Plot ---
fig, ax = plt.subplots(figsize=(7, 7), facecolor='#F7F7F7')
ax.set_facecolor('#F7F7F7')

# Draw each cell type as a separate scatter layer so the legend is clean
for ct in unique_types:
    subset = df[df['cell_type'] == ct]
    ax.scatter(
        subset['centroid_x'],
        subset['centroid_y'],
        c=palette.get(ct, '#AAAAAA'),
        s=90,
        edgecolors='white',
        linewidths=0.6,
        zorder=3,
        label=type_labels.get(ct, f'Type {ct}'),
    )

    # Annotate each centroid with its cell_id
    for _, row in subset.iterrows():
        ax.annotate(
            str(int(row['cell_id'])),
            xy=(row['centroid_x'], row['centroid_y']),
            fontsize=5,
            ha='center',
            va='center',
            color='white',
            fontweight='bold',
            zorder=4,
        )

# Grid lines
ax.xaxis.set_minor_locator(MultipleLocator(5))
ax.yaxis.set_minor_locator(MultipleLocator(5))
ax.grid(which='major', color='#DDDDDD', linewidth=0.8, zorder=1)
ax.grid(which='minor', color='#EEEEEE', linewidth=0.4, zorder=1)

# Axis limits with a small margin
margin = 5
ax.set_xlim(0 - margin, 99 + margin)
ax.set_ylim(0 - margin, 99 + margin)

ax.set_xlabel('x', fontsize=11)
ax.set_ylabel('y', fontsize=11)
ax.set_title(
    f"{FILE_NAME}\n"
    f"Type: {sim_type}  |  Adhesiveness: {adhesive}  |  "
    f"ID: {sim_id}  |  Generation: {generation}",
    fontsize=9, pad=12
)

# Legend
patches = [
    mpatches.Patch(
        facecolor=palette.get(ct, '#AAAAAA'),
        edgecolor='white',
        label=type_labels.get(ct, f'Type {ct}')
    )
    for ct in unique_types
]
ax.legend(
    handles=patches,
    loc='upper right',
    fontsize=8,
    framealpha=0.9,
    title='Cell type',
    title_fontsize=8,
)

plt.tight_layout()

out_name = FILE_NAME.replace('.vtk', '_centroids.png')
out_path = os.path.join(OUTPUT_DIR, out_name)
plt.savefig(out_path, dpi=150, bbox_inches='tight')
print(f"Plot saved to: {out_path}")
plt.show()
