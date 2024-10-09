# Exploración sistemática de morfoespacio
## Adhesion diferencial entre dos poblaciones celulares A y B e ignorando su interacción con el medio
## Energías de adhesividad A-A, B-B, A-B

#%%
########################################################################
## Method 2 (alternative)
########################################################################
from cc3d import *
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService
from cc3d.core.PyCoreSpecs import PottsCore, CellTypePlugin, VolumePlugin, ContactPlugin, BlobInitializer
from cc3d.core.PySteppables import SteppableBasePy
import numpy as np
import csv
from time import time
import logging

#%%

def adhesion(jaa, jab, jbb):
    print("checkpoint 1")
    # Specify a two-dimensional simulation with a 100x100 lattice and second-order Potts neighborhood.
    potts_specs = PottsCore(dim_x=100, dim_y=100, neighbor_order=1)
    # Define two cell types called "A" and "B".
    cell_type_specs = CellTypePlugin("A", "B")
    # Assign a volume constraint to both cell types.
    volume_specs = VolumePlugin()
    volume_specs.param_new("A", target_volume=50, lambda_volume=2)
    volume_specs.param_new("B", target_volume=50, lambda_volume=2)
    # Assign adhesion between cells by type.
    contact_specs = ContactPlugin(neighbor_order=4)
    contact_specs.param_new(type_1="Medium", type_2="A", energy=0)
    contact_specs.param_new(type_1="Medium", type_2="B", energy=0)
    contact_specs.param_new(type_1="A", type_2="A", energy=jaa)
    contact_specs.param_new(type_1="A", type_2="B", energy=jab)
    contact_specs.param_new(type_1="B", type_2="B", energy=jbb)
    # Initialize cells as a blob with a random distribution by type.
    blob_init_specs = BlobInitializer()
    blob_init_specs.region_new(width=5, radius=20, center=(50, 50, 0), cell_types=("A", "B"))
    # Launch a simulation and register all specifications    
    cc3d_sim = CC3DSimService()
    cc3d_sim.register_specs([potts_specs, cell_type_specs, volume_specs, contact_specs, blob_init_specs])
    #cc3d_sim.register_steppable(steppable=adhesionSteppable, frequency=1)
    print("Checkpoint 2")
    cc3d_sim.run()
    cc3d_sim.init()
    cc3d_sim.start()
    cc3d_sim.visualize()
    cc3d_sim.finish()
    print("Simulation finished")

adhesion(0,0,0)
adhesion(5,5,5)
adhesion(10,10,10)
# adhenergy = []
# for i in range (5):
#     for j in range (5):
#         for k in range (5):
#             adhenergy.append([i,j,k])
# for l in adhenergy:
    

#%%
# ##################################################################
# ## Cosas útiles
# ##################################################################
# Lista los métodos y atributos de una clase
# dir(variablex[0][2])

# # Nos quedamos con los métodos que no comienzan con '__'
# metodos = [d for d in dir(variablex[0][2]) if not d.startswith('_')]

# # Ejecuta cada una de los métodos y atributos del primer elemento de la variablex
# for i in metodos:
#     print(i, ': ', eval(f'variablex[0][2].{i}'))
# 
# # Get neighbours
# for cell in self.cell_list:
#    neighbor_list = self.get_cell_neighbor_data_list(cell)

# # Draw from normal distribution
# gauss = []
# for i in  range(100):
#     gauss.append(random.gauss(0,1))
# (n2, bins2) = numpy.histogram(gauss, bins=10)

# # Save image
# save_img(file_path="clusters.png")

# Stop simulation
# self.stop_simulation()
# self.set_max_mcs(100000)