import os
import pyvista as pv
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

os.chdir('/home/adminc/Documents/admin_cc3d/Output/homo_11x11_240925')

# Using matplotlib for 2D visualization
def visualize_with_matplotlib(filename):

    # Read the VTK file
    mesh = pv.read('sim_1_1_1_30500.vtk')
    
    # Extract dimensions and data
    dims = mesh.dimensions
    cell_types = mesh['CellType'].reshape(dims[1], dims[0])
    
    # Define colors for each cell type
    cmap_colors = {
        0: "#ffffff", # white for medium
        1: "#dc267f", # pink
        2: "#ffb000", # yellow
    }
    
    # Create a custom colormap
    unique_types = np.unique(cell_types)
    colors_list = [cmap_colors.get(int(t), '#95a5a6') for t in unique_types]
    
    # Create figure
    fig, ax = plt.subplots(figsize=(12, 12))
    
    # Plot with grid lines for cell borders
    im = ax.imshow(
        cell_types,
        cmap=plt.cm.colors.ListedColormap(colors_list),
        interpolation='nearest',
        origin='lower',
        vmin=unique_types.min(),
        vmax=unique_types.max()
    )
    
    # Add grid for cell borders
    ax.set_xticks(np.arange(-0.5, dims[0], 1), minor=True)
    ax.set_yticks(np.arange(-0.5, dims[1], 1), minor=True)
    ax.grid(which='minor', color='black', linestyle='-', linewidth=0.5)
    ax.tick_params(which='minor', size=0)
    
    # Remove major ticks
    ax.set_xticks([])
    ax.set_yticks([])
    
    # Add title
    ax.set_title('Cell Type Visualization', fontsize=16, fontweight='bold')
    
    # Create legend
    legend_elements = [
        mpatches.Patch(facecolor=cmap_colors.get(int(t), '#95a5a6'), 
                      edgecolor='black',
                      label=f'Type {int(t)}')
        for t in unique_types
    ]
    ax.legend(handles=legend_elements, loc='upper right', fontsize=12)
    
    # Add colorbar
    cbar = plt.colorbar(im, ax=ax, ticks=unique_types, fraction=0.046, pad=0.04)
    cbar.set_label('Cell Type', rotation=270, labelpad=20, fontsize=12)
    
    plt.tight_layout()
    plt.show()
    
    return fig, ax


# Call the matplotlib version
print("\nGenerating matplotlib visualization...")
fig, ax = visualize_with_matplotlib('sim_1_1_1_30500.vtk')

# Optional: Save the figure
# fig.savefig('cell_visualization.png', dpi=300, bbox_inches='tight')


# # For visualizing multiple fields (CellId, ClusterId)
# def visualize_all_fields(filename):
#     """
#     Visualize all three fields in the VTK file
#     """
#     mesh = pv.read(filename)
#     dims = mesh.dimensions
    
#     fields = ['CellType', 'CellId', 'ClusterId']
    
#     fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    
#     for idx, field in enumerate(fields):
#         if field in mesh.array_names:
#             data = mesh[field].reshape(dims[1], dims[0])
            
#             im = axes[idx].imshow(
#                 data,
#                 cmap='viridis' if field != 'CellType' else 'tab10',
#                 interpolation='nearest',
#                 origin='lower'
#             )
            
#             # Add grid for borders
#             axes[idx].set_xticks(np.arange(-0.5, dims[0], 1), minor=True)
#             axes[idx].set_yticks(np.arange(-0.5, dims[1], 1), minor=True)
#             axes[idx].grid(which='minor', color='gray', linestyle='-', linewidth=0.2)
#             axes[idx].tick_params(which='minor', size=0)
#             axes[idx].set_xticks([])
#             axes[idx].set_yticks([])
            
#             axes[idx].set_title(field, fontsize=14, fontweight='bold')
            
#             # Add colorbar
#             cbar = plt.colorbar(im, ax=axes[idx], fraction=0.046, pad=0.04)
#             cbar.set_label(field, rotation=270, labelpad=15)
    
#     plt.tight_layout()
#     plt.show()
    
#     return fig, axes


# # Visualize all fields
# print("\nGenerating visualization for all fields...")
# fig_all, axes_all = visualize_all_fields('sim_1_1_1_30500.vtk')

# # Optional: Save the figure
# # fig_all.savefig('all_fields_visualization.png', dpi=300, bbox_inches='tight')