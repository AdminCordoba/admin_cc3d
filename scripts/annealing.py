# Annealing: 2 cycle_lens
from cc3d.core.PySteppables import *
from cc3d.core.PyCoreSpecs import *

pottstemp = 10
cycle_len = 100
num_cycles = 2

for i in range(1, num_cycles+1):
    print(i)

class TempAnnealingSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        print(f'Number of cells: {self.cell_list.inventory.getCellInventorySize()}')
        print("TempAnnealingSteppable")
        print(f'Pottstemp: {pottstemp}')

    def step(self, mcs):
        # cycle 1
        match mcs:
            case _ if mcs == 0 or mcs == cycle_len:
                pottstemp = 70
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > (cycle_len/(1/3)) and mcs <= (cycle_len/(2/3)) and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.20
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > (cycle_len/(2/3)) and mcs <= (cycle_len/(8/9)) and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.05
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > (cycle_len/(8/9)) and mcs < cycle_len and mcs % 100 == 0:
                pottstemp = 0
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
        # cycle 2
            case _ if mcs > 11000 and mcs <= 14000 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.20
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 14000 and mcs <= 17000 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.05
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 17000 and mcs % 100 == 0:
                pottstemp = 0
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')

    def finish(self):
        return

    def on_stop(self):
        return

# Métodos que exploré para imprimir la temperatura:
# print(self.specs.registry.core_specs["potts"].fluctuation_amplitude_const())
# print(self.specs.registry.core_specs["potts"].__dir__())
# print(self.specs.registry.core_specs["potts"].__getattribute__("fluctuation_amplitude"))
# print(self.specs.registry.xml.CC3DXMLElement.)
# print(self.specs.registry.xml.ElementCC3D)
# print(self.specs.registry.xml.getCC3DXMLElementString)
# print(self.specs.registry.register_spec)
# print(self.specs.registry.MASTERELEMENT) ####
# print(self.specs.registry.inject)
# print(self.specs.registry.core_specs.values()) #####
# print(self.specs.registry.core_specs.values()[CompuCell])
# print(self.specs.registry.core_specs.values()[CompuCellSetup])
# print(self.specs.registry.core_specs.values()[CoreSpecsAccessor])
# print(self.specs.registry.core_specs.values()[PottsCore])
# print(self.specs.registry.core_specs.get("potts")) ####
# print(self.specs.registry.core_specs.copy())
# print(self.specs.registry.core_specs.setdefault())
# print(self.specs.registry.core_specs.popitem())
# print(self.specs.registry.core_specs.update())
# print(self.specs.registry.core_specs.clear())