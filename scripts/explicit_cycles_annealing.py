# Annealing: 2 cycles
from cc3d.core.PySteppables import *
from cc3d.core.PyCoreSpecs import *

pottstemp = 10

class TempAnnealingSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        print(f'Number of cells: {self.cell_list.inventory.getCellInventorySize()}')
        print("TempAnnealingSteppable")

    def step(self, mcs):
        global pottstemp
        print(f'Pottstemp (steppable): {pottstemp}')
        # cycle 1
        match mcs:
            case 0:
                pottstemp = 70
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 300 and mcs <= 600 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.20
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 600 and mcs <= 800 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.05
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 800 and mcs < 900 and mcs % 100 == 0:
                pottstemp = 0
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
        # cycle 2
            case 900:
                pottstemp = 70
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 1100 and mcs <= 1400 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.20
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 1400 and mcs <= 1700 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 0.05
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 1700 and mcs % 100 == 0:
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