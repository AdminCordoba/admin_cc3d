import os
import pyvista as pv
import numpy as np

# Read the VTK file
os.chdir('/home/adminc/Documents/admin_cc3d/Output/homo_11x11_240925')
mesh = pv.read('sim_1_1_1_30500.vtk')

# Extract the CellType data
cell_types = mesh['CellType']

# Get unique cell types for color mapping
unique_types = np.unique(cell_types)

# Define a color map for different cell types
color_map = {
    0: "#ffffff", # white for medium
    1: "#dc267f", # pink
    2: "#ffb000", # yellow
}

# Helper function to convert hex to RGBA array (values between 0 and 1)
def hex_to_rgba(hex_color):
    hex_color = hex_color.lstrip('#')
    r, g, b = tuple(int(hex_color[i:i+2], 16) for i in (0, 2, 4))
    return [r/255.0, g/255.0, b/255.0, 1.0]

# Create RGB array for coloring
colors = np.zeros((len(cell_types), 4))
for i, cell_type in enumerate(cell_types):
    hex_color = color_map.get(int(cell_type), '#7f8c8d')  # Default gray
    colors[i] = hex_to_rgba(hex_color)

# Add colors to the mesh
mesh['colors'] = colors

# Create a plotter
plotter = pv.Plotter()

# Add the mesh with cell borders
plotter.add_mesh(
    mesh,
    scalars='colors',
    rgb=True,
    show_edges=True,          # Show cell borders
    edge_color='black',        # Border color
    line_width=1,             # Border thickness
    show_scalar_bar=False
)

# Set camera to view from above (2D view)
plotter.view_xy()

# Add title
plotter.add_text('Cell Type Visualization', font_size=12, position='upper_edge')

# Show the plot
plotter.show()