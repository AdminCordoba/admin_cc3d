from cc3d.core.PySteppables import *
from cc3d.core.PyCoreSpecs import *
import os
import pandas as pd

os.chdir('/home/admincordoba/Documents/Adhesividad/scripts')
pottstemp = 10
temp_evol = []
# energy_evol = []

###################################
# Temperature Annealing Steppable #
###################################
class TempAnnealingSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        # Print number of cells and check that steppable is called at start of simulation
        print(f'Number of starting cells: {self.cell_list.inventory.getCellInventorySize()}')
        print("TempAnnealingSteppable")

    def step(self, mcs):
        # Every step mcs is matched against several cases in which temperature is changed
        global pottstemp
        match mcs:
            case 500 | 5500 | 10500 | 15500 | 20500 | 25500:
                pottstemp = 70
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
            case _ if (mcs >= 1500 and mcs < 3500 and mcs % 10 == 0) or (mcs >= 6500 and mcs < 8500 and mcs % 10 == 0) or (mcs >= 11500 and mcs < 13500 and mcs % 10 == 0) or (mcs >= 16500 and mcs < 18500 and mcs % 10 == 0) or (mcs >= 21500 and mcs < 23500 and mcs % 10 == 0) or (mcs >= 26500 and mcs < 28500 and mcs % 10 == 0):
                pottstemp = float(pottstemp) - 0.20
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
            case _ if (mcs >= 3500 and mcs < 5000 and mcs % 10 == 0) or (mcs >= 8500 and mcs < 10000 and mcs % 10 == 0) or (mcs >= 13500 and mcs < 15000 and mcs % 10 == 0) or (mcs >= 18500 and mcs < 20000 and mcs % 10 == 0) or (mcs >= 23500 and mcs < 25000 and mcs % 10 == 0) or (mcs >= 28500 and mcs < 30000 and mcs % 10 == 0):
                pottstemp = float(pottstemp) - 0.10
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
            case 5000 | 10000 | 15000 | 20000 | 25000 | 30000:
                pottstemp = 10
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp

        temp_evol.append(pottstemp)
        # energy_evol.append(self.potts.getEnergy())

    def finish(self):
        data = {'Pottstemp': temp_evol} #, 'Total system energy': energy_evol}
        df = pd.DataFrame(data)
        df.to_csv('temp_energy.csv', index=False)
        print(f'Number of finishing cells: {self.cell_list.inventory.getCellInventorySize()}')

    def on_stop(self):
        return