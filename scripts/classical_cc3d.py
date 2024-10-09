# Exploración sistemática de morfoespacio
## Adhesion diferencial entre dos poblaciones celulares A y B e ignorando su interacción con el medio
## Energías de adhesividad A-A, B-B, A-B

#%%
########################################################################
## Method 2: Do everything with CC3D Python package
########################################################################
from cc3d import *
from cc3d.core.PySteppables import *
import numpy as np
from cc3d import CompuCellSetup
import csv
from time import time
import logging

logger = logging.getLogger()
logger.setLevel(logging.DEBUG)
logging.basicConfig(format='%(asctime)s - %(message)s', datefmt='%d-%b-%y %H:%M:%S')

adhenergy = []
for i in range (5):
    for j in range (5):
        for k in range (5):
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
    PottsElmnt.ElementCC3D("Steps",{},"10000")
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
    
    CompuCellSetup.set_simulation_xml_description(CompuCell3DElmnt)

    CompuCellSetup.set_simulation_xml_description(CompuCell3DElmnt)


class outputSteppable(SteppableBasePy):
    last_time = 0

    def __init__(self, frequency=1):

        SteppableBasePy.__init__(self,frequency)

    def start(self):
        """
        Called before MCS=0 while building the initial simulation
        """

    def step(self, mcs):
        """
        Called every frequency MCS while executing the simulation
        
        :param mcs: current Monte Carlo step
        """
        
        # print at most each 5s
        if time() - self.last_time >= 5:
            temp = os.popen("sensors | grep 'Package id 0'").read().split("  ")[1]
            logger.info(f"I am alive (iter:{mcs}) temp: {temp}")
            self.last_time = time()

        if mcs > 10:
            self.stop_simulation()

    def finish(self):
        """
        Called after the last MCS to wrap up the simulation
        """

    def on_stop(self):
        """
        Called if the simulation is stopped before the last MCS
        """
        #request_screenshot(mcs = 10000, screenshot_label = str(l))


output = []
for l in adhenergy:
    jaa=l[0]
    jab=l[1]
    jbb=l[2]
    # log the new iteration
    logger.info(f"Configuring a new simulation with {l}")
    configure_simulation(jaa, jab, jbb)
    logger.debug(f"Setting outputSteppable")
    sim_info = outputSteppable(frequency=1)
    logger.debug(f"Starting compucell")
    CompuCellSetup.register_steppable(steppable=sim_info)
    CompuCellSetup.run()
    logger.debug("Compucell has ended")
    cellfield = sim_info.field.cell_field
    print(cellfield)
    print(cellfield[138,138,0])
    print(sim_info.field.cell_field.id)
    cells = [(x, y, cellfield[x,y,0]) for x in range(256) for y in range(256) if cellfield[x,y,0] != None]
    for m in range(len(cells)):
        output.append(['sim_'+str(jaa)+str(jab)+str(jbb), cells[m][0], cells[m][1], cells[m][2].id, cells[m][2].type])

with open('output.csv', 'w', newline='') as f:
    writer = csv.writer(f)
    writer.writerows(output)