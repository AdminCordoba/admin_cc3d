# Annealing: 2 cycles
from cc3d.core.PySteppables import *
from cc3d.core.PyCoreSpecs import PottsCore

class TempAnnealingSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        print("TempAnnealingSteppable")
        print(self.cell_list.inventory.getCellInventorySize())

    def step(self, mcs):
        return
        # cycle 1
        # match mcs:
        #     case 0:
        #         self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(0)
        # print(f'Step:{mcs}, changed temp to {}')
        # elif mcs > 3000 and mcs <= 6000 and mcs % 10 == 0:
        #     pottstemp = float(pottstemp) - 0.20
        #     print(f'Step:{mcs}, changed temp to {pottstemp}')
        # elif mcs > 6000 and mcs <= 8000 and mcs % 10 == 0:
        #     pottstemp = float(pottstemp) - 0.05
        #     print(f'Step:{mcs}, changed temp to {pottstemp}')
        # elif mcs > 8000 and mcs < 9000 and mcs % 100 == 0:
        #     pottstemp = 0
        #     print(f'Step:{mcs}, changed temp to {pottstemp}')
        # # cycle 2
        # elif mcs == 9000:
        #     pottstemp = 70
        #     print(f'Step:{mcs}, changed temp to {pottstemp}')
        # elif mcs > 11000 and mcs <= 14000 and mcs % 10 == 0:
        #     pottstemp = float(pottstemp) - 0.20
        #     print(f'Step:{mcs}, changed temp to {pottstemp}')
        # elif mcs > 14000 and mcs <= 17000 and mcs % 10 == 0:
        #     pottstemp = float(pottstemp) - 0.05
        #     print(f'Step:{mcs}, changed temp to {pottstemp}')
        # elif mcs > 17000 and mcs % 100 == 0:
        #     pottstemp = 0
        #     print(f'Step:{mcs}, changed temp to {pottstemp}')
        # else:
        #     pottstemp = 10
        #     print(f'Step:{mcs}, temp: {pottstemp}')


    def finish(self):
        return

    def on_stop(self):
        return