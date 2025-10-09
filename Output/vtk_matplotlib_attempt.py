from plot_vtk_matplotlib import plot_vtk_file
import os

os.chdir('/home/adminc/Documents/admin_cc3d/Output/homo_11x11_240925')

# Plot a 2D slice of the VTK file
plot_vtk_file("sim_1_1_1_30500.vtk", z_range=[0.1, 0.2], field="your_scalar_field")