from cc3d.core.PySteppables import *
from cc3d.core.PyCoreSpecs import *
# import os
# import pandas as pd

# os.chdir('/home/admincordoba/Documents/Adhesividad/scripts')
pottstemp = 10
# temp_evol = []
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
        # Every step, temperature is printed out and mcs is matched against several cases in which
        # temperature is changed
        global pottstemp
        # 1st cycle: during the first 499 steps the temperature is set at 10 in the main function in
        # the homo_morphospace_singleSim script. At step 500, temperature is changed to 500. We are currently
        # working with a temperature of 500 because we want to be able to clearly see when the simulation's
        # behaviour changes. After 1000 steps, the 'cool-down' proccess begins, where temperature is slowly
        # decreased. After 4000 steps the temperature is set again to 10, in order to stabilize the pattern.
        match mcs:
            case 500:
                pottstemp = 70
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 1500 and mcs < 3500 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.20
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 3500 and mcs < 5000 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.10
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 5000 and mcs < 5500 and mcs % 10 == 0:
                pottstemp = 10
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
        # 2nd cycle: after 500 steps of stabilizing at a temperature of 10, a second cycle is repeated
        # where the temperature is increased again to 500, and after a 1000 steps slowly decreased, until
        # set again to 10.
            case 5500:
                pottstemp = 70
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 6500 and mcs < 8500 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.20
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 8500 and mcs < 10000 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.10
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 10000 and mcs < 10500 and mcs % 10 == 0:
                pottstemp = 10
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
        # 3rd cycle:
        match mcs:
            case 10500:
                pottstemp = 70
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 11500 and mcs < 13500 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.20
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 13500 and mcs < 15000 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.10
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 15000 and mcs < 15500 and mcs % 10 == 0:
                pottstemp = 10
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
        # 4th cycle:
            case 15500:
                pottstemp = 70
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 16500 and mcs < 18500 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.20
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 18500 and mcs < 20000 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.10
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs >= 20000 and mcs < 20500 and mcs % 10 == 0:
                pottstemp = 10
                for cell in self.cellList:
                    cell.fluctAmpl = pottstemp
                print(f'Step:{mcs}, changed temp to {pottstemp}')

        # print(f'Pottstemp (steppable): {pottstemp}')
        # temp_evol.append(pottstemp)
        # energy_evol.append(self.potts.getEnergy())

    def finish(self):
        # data = {'Pottstemp': temp_evol, 'Total system energy': energy_evol}
        # df = pd.DataFrame(data)
        # df.to_csv('temp_energy.csv', index=False)
        print(f'Number of finishing cells: {self.cell_list.inventory.getCellInventorySize()}')

    def on_stop(self):
        return