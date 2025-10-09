import os
import pyvista as pv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import colors

# Load the VTK file
os.chdir('/home/adminc/Documents/admin_cc3d/Output/homo_11x11_240925')
mesh = pv.read('sim_1_1_1_30500.vtk')
print(mesh.array_names)

# points = mesh.points
# x, y, z = points.T

cell_ids = mesh["CellId"]
cell_types = mesh["CellType"]
dims = mesh.dimensions[:2]
cell_ids = cell_ids.reshape(dims, order="F")
cell_types = cell_types.reshape(dims, order="F")

# Color by cell-type
type_colors = {
    0: "#ffffff",  # medium = white
    1: "#dc267f",  # pink
    2: "#ffb000",  # yellow
}
cmap = colors.ListedColormap([type_colors[k] for k in sorted(type_colors.keys())])
bounds = sorted(type_colors.keys())
norm = colors.BoundaryNorm(bounds, cmap.N)
# colors = [type_colors.get(t, "#999999") for t in cell_types]  # default gray if not in dict

# Compute cell edges (where adjacent IDs differ)
edges = np.zeros_like(cell_ids, dtype=bool)
edges[:-1, :] |= cell_ids[:-1, :] != cell_ids[1:, :]
edges[:, :-1] |= cell_ids[:, :-1] != cell_ids[:, 1:]

# Plot
plt.figure(figsize=(8, 6))
# plt.scatter(x, y, c=colors, s=10)
plt.imshow(cell_types.T, origin="lower", cmap=cmap, norm=norm)
plt.contour(edges.T, levels=[0.5], colors='k', linewidths=0.4)
plt.axis("equal")
plt.xlabel("X")
plt.ylabel("Y")
plt.title("Cell Types")
plt.show()
