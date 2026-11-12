import os
import pyvista as pv
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import LineCollection
import numpy as np

##################################
# Visualización de morfoespacios #
##################################

os.chdir('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/combined_K')
input_dir = '/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/combined_K'
output_dir = '/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/combined_K/cutt-off_patterns'

# Matplotlib function for 2D visualization with cell borders
def visualize_with_matplotlib(filename):
    
    # Read the VTK file
    mesh = pv.read(filename)
    
    # Extract dimensions and data
    dims = mesh.dimensions
    cell_types = mesh['CellType'].reshape(dims[1], dims[0])
    cell_ids = mesh['CellId'].reshape(dims[1], dims[0])
    
    # Define colors for each cell type
    cmap_colors = {
        0: "#ffffff", # white for medium
        1: "#dc267f", # pink
        2: "#ef7ea8", # pale pink
        3: "#ffb000", # yellow
        4: "#ffe284", # pale yellow
    }
    
    # Create RGB image based on cell types
    rgb_image = np.zeros((dims[1], dims[0], 3))
    for cell_type, color in cmap_colors.items():
        mask = cell_types == cell_type
        hex_color = color.lstrip('#')
        r, g, b = tuple(int(hex_color[i:i+2], 16) for i in (0, 2, 4))
        rgb_image[mask] = [r/255.0, g/255.0, b/255.0]
    
    # Find cell boundaries using CellId
    # A boundary exists where neighboring pixels have different CellIds
    boundaries = np.zeros_like(cell_ids, dtype=bool)
    
    # Check horizontal neighbors
    boundaries[:, :-1] |= cell_ids[:, :-1] != cell_ids[:, 1:]
    boundaries[:, 1:] |= cell_ids[:, :-1] != cell_ids[:, 1:]
    
    # Check vertical neighbors
    boundaries[:-1, :] |= cell_ids[:-1, :] != cell_ids[1:, :]
    boundaries[1:, :] |= cell_ids[:-1, :] != cell_ids[1:, :]
    
    # Create figure
    fig, ax = plt.subplots(figsize=(12, 12))
    
    # Plot the colored image
    ax.imshow(rgb_image, interpolation='nearest', origin='lower')
    
    # Overlay cell boundaries. Create boundary lines by finding edge pixels.
    # Create line segments for cell boundaries
    segments = []
    
    # Horizontal boundaries
    for i in range(dims[1]):
        for j in range(dims[0] - 1):
            if cell_ids[i, j] != cell_ids[i, j + 1]:
                # Vertical line between (j, i) and (j+1, i)
                segments.append([(j + 0.5, i - 0.5), (j + 0.5, i + 0.5)])
    
    # Vertical boundaries
    for i in range(dims[1] - 1):
        for j in range(dims[0]):
            if cell_ids[i, j] != cell_ids[i + 1, j]:
                # Horizontal line between (j, i) and (j, i+1)
                segments.append([(j - 0.5, i + 0.5), (j + 0.5, i + 0.5)])
    
    # Create line collection with custom linewidth
    lc = LineCollection(segments, colors='black', linewidths=0.5)
    ax.add_collection(lc)

    # Remove ticks
    ax.set_xticks([])
    ax.set_yticks([])
    
    # Add title
    ax.set_title(f'{filename}', fontsize=16, fontweight='bold')
    
    # Create legend with custom labels for cell types
    unique_types = np.unique(cell_types[cell_types > 0])  # Exclude type 0 if background
    
    type_labels = {
        1: 'a1',
        2: 'a2',
        3: 'b1',
        4: 'b2'
    }

    legend_elements = [
        mpatches.Patch(facecolor=cmap_colors.get(int(t), '#95a5a6'), 
                      edgecolor='black',
                      label=type_labels.get(int(t), f'Type{int(t)}'))
        for t in unique_types
    ]
    ax.legend(handles=legend_elements, loc='upper right', fontsize=12)
    
    # Add info text
    num_cells = len(np.unique(cell_ids[cell_ids > 0]))
    ax.text(0.02, 0.98, f'Number of cells: {num_cells}', 
            transform=ax.transAxes, fontsize=10, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    
    plt.tight_layout()

    return fig, ax

# Iteratively call the matplotlib function and save each figure
files = [file for file in os.listdir(input_dir) if file.endswith('.vtk')]

for file in files:
    fig, ax = visualize_with_matplotlib(file)
    figname = file.replace('.vtk', '.png')
    figdir = os.path.join(output_dir, figname)
    fig.savefig(figdir, dpi=300, bbox_inches='tight')
    plt.close()
    print(f" Imagen guardada en: {figdir}")