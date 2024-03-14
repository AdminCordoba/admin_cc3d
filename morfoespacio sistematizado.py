#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jan 23 10:37:53 2024

@author: admincordoba
"""

# Exploración sistemática de morfoespacio
## Adhesion diferencial entre dos poblaciones celulares A y B e ignorando su interacción con el medio
## Energías de adhesividad A-A, B-B, A-B

#%% Method 1 (blackbox method): Call CC3D file in each iteration
from cc3d import *
from cc3d.CompuCellSetup.CC3DCaller import CC3DCaller

for i in range (3):
    for j in range (3):
        for k in range (3):
            adhenergy = [i,j,k]
            simx = CC3DCaller(cc3d_sim_fname = '/home/admincordoba/Documents/Adhesividad/adhesion_xmlpy/adhesion_xmlpy.cc3d', 
                              output_dir = '/home/admincordoba/Documents/Adhesividad/Output', 
                              sim_input = adhenergy).run()
            simname = 'phenotype' + ' ' + str(i) + ',' + str(j) + ',' + str(k)
simname = simx['result']


#%% Method 2: Do everything with CC3D Python package
from cc3d import *
from pathlib import Path
output_dir = '/home/admincordoba/Documents/Adhesividad/Output/morfoespacio'

adhenergy = []
for i in range (1):
    for j in range (1):
        for k in range (1):
            adhenergy.append([i,j,k])


def configure_simulation(jaa, jab, jbb):

    from cc3d.core.XMLUtils import ElementCC3D
    
    CompuCell3DElmnt=ElementCC3D("CompuCell3D",{"Revision":"0","Version":"4.4.0"})
    
    MetadataElmnt=CompuCell3DElmnt.ElementCC3D("Metadata")
    
    # Basic properties simulation
    MetadataElmnt.ElementCC3D("NumberOfProcessors",{},"8")
    MetadataElmnt.ElementCC3D("DebugOutputFrequency",{},"10")
    PottsElmnt=CompuCell3DElmnt.ElementCC3D("Potts")
    
    # Basic properties of CPM (GGH) algorithm
    PottsElmnt.ElementCC3D("Dimensions",{"x":"256","y":"256","z":"1"})
    PottsElmnt.ElementCC3D("Steps",{},"100000")
    PottsElmnt.ElementCC3D("Temperature",{},"10.0")
    PottsElmnt.ElementCC3D("NeighborOrder",{},"1")
    
    # Listing all cell types in the simulation
    PluginElmnt=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"CellType"})
    PluginElmnt.ElementCC3D("CellType",{"TypeId":"0","TypeName":"Medium"})
    PluginElmnt.ElementCC3D("CellType",{"TypeId":"1","TypeName":"A"})
    PluginElmnt.ElementCC3D("CellType",{"TypeId":"2","TypeName":"B"})
    
    PluginElmnt_1=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"Volume"})
    PluginElmnt_1.ElementCC3D("VolumeEnergyParameters",{"CellType":"A","LambdaVolume":"2.0","TargetVolume":"50"})
    PluginElmnt_1.ElementCC3D("VolumeEnergyParameters",{"CellType":"B","LambdaVolume":"2.0","TargetVolume":"50"})
    
    PluginElmnt_2=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"CenterOfMass"})
    
    PluginElmnt_3=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"NeighborTracker"})
    
    PluginElmnt_4=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"PixelTracker"})
    
    PluginElmnt_5=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"BoundaryPixelTracker"})
    PluginElmnt_5.ElementCC3D("NeighborOrder",{},"1")
    
    # Specification of adhesion energies
    PluginElmnt_6=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"Contact"})
    PluginElmnt_6.ElementCC3D("Energy",{"Type1":"Medium","Type2":"Medium"},"0.0")
    PluginElmnt_6.ElementCC3D("Energy",{"Type1":"Medium","Type2":"A"},"0.0")
    PluginElmnt_6.ElementCC3D("Energy",{"Type1":"Medium","Type2":"B"},"0.0")
    PluginElmnt_6.ElementCC3D("Energy",{"Type1":"A","Type2":"A"},str(jaa))
    PluginElmnt_6.ElementCC3D("Energy",{"Type1":"A","Type2":"B"},str(jab))
    PluginElmnt_6.ElementCC3D("Energy",{"Type1":"B","Type2":"B"},str(jbb))
    PluginElmnt_6.ElementCC3D("NeighborOrder",{},"4")
    
    # Initial layout of cells in the form of spherical (circular in 2D) blob
    SteppableElmnt=CompuCell3DElmnt.ElementCC3D("Steppable",{"Type":"BlobInitializer"})
    RegionElmnt=SteppableElmnt.ElementCC3D("Region")
    RegionElmnt.ElementCC3D("Center",{"x":"128","y":"128","z":"0"})
    RegionElmnt.ElementCC3D("Radius",{},"51")
    RegionElmnt.ElementCC3D("Gap",{},"0")
    RegionElmnt.ElementCC3D("Width",{},"7")
    RegionElmnt.ElementCC3D("Types",{},"A,B")
    
    CompuCellSetup.setSimulationXMLDescription(CompuCell3DElmnt)

    CompuCellSetup.setSimulationXMLDescription(CompuCell3DElmnt)


from cc3d.core.PySteppables import *
import numpy as np

class outputSteppable(SteppableBasePy):

    def __init__(self, frequency=1):

        SteppableBasePy.__init__(self,frequency)

    def start(self):
        """
        Called before MCS=0 while building the initial simulation
        """

    def step(self, mcs=100):
        """
        Called every frequency MCS while executing the simulation
        
        :param mcs: current Monte Carlo step
        """
        # request_screenshot()
        
        # output_path = Path(output_dir).joinpath('step_' + str(mcs).zfill(3) + '.dat')
        # with open(output_path, 'w') as fout:
        #     cells = self.field.cell_field
        #     for x, y, z in self.every_pixel():
        #         fout.write('{} {} {} {}\n'.format(x, y, z, cells[x, y, z]))

        for cell in self.cell_list:
            print("cell.id=",cell.id)

    def finish(self):
        """
        Called after the last MCS to wrap up the simulation
        """

    def on_stop(self):
        """
        Called if the simulation is stopped before the last MCS
        """


from cc3d import CompuCellSetup
for l in adhenergy:
    jaa=l[0]
    jab=l[1]
    jbb=l[2]
    configure_simulation(jaa, jab, jbb)
    step = outputSteppable(frequency=1)
    CompuCellSetup.register_steppable(steppable=outputSteppable(frequency=1))
    CompuCellSetup.run()

##Pending2: how to save sim phenotypic results
## Pending2: how to display phenotype?


#%% Method 2 (alternative)
from cc3d import *
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService
from cc3d.core.PyCoreSpecs import PottsCore, CellTypePlugin, VolumePlugin, ContactPlugin, BlobInitializer
from cc3d.core.PySteppables import SteppableBasePy

adhenergy = []
for i in range (3):
    for j in range (3):
        for k in range (3):
            adhenergy.append([i,j,k])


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
contact_specs.param_new(type_1="A", type_2="A", energy=0)
contact_specs.param_new(type_1="A", type_2="B", energy=0)
contact_specs.param_new(type_1="B", type_2="B", energy=0)
# Initialize cells as a blob with a random distribution by type.
blob_init_specs = BlobInitializer()
blob_init_specs.region_new(width=5, radius=20, center=(50, 50, 0), cell_types=("A", "B"))

# # Define adhesion parameters
# jaa=
# jab=
# jbb=

# class adhesionSteppable(SteppableBasePy):
#     def start(self):
#         """Applies initial adhesion parameters to all cells during startup"""
#         for cell in self.cell_list:
#             if cell.type == self.A:
#                 cell.Contact =  
#             if cell.type == self.B:
#                 cell.


# Execute 10k steps and update the target volume along the way
num_steps = 10000
while cc3d_sim.current_step < num_steps:
    target_volume = target_volume_init * (1.0 + cc3d_sim.current_step / num_steps)
    cc3d_sim.step()


# Launch a simulation and register all specifications
for l in adhenergy:
    cc3d_sim = CC3DSimService()
    cc3d_sim.register_specs([potts_specs, cell_type_specs, volume_specs, contact_specs, blob_init_specs])
    cc3d_sim.register_steppable(steppable=adhesionSteppable, frequency=1)
    cc3d_sim.run()
    cc3d_sim.init()
    cc3d_sim.start()
    cc3d_sim.visualization()

#%%

for i in metodos:
    print(eval(f'variablex[0].{i}'))
    
