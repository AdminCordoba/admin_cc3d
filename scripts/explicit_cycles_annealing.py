from cc3d.core.PySteppables import *
from cc3d.core.PyCoreSpecs import *

pottstemp = 10

###################################
# Temperature Annealing Steppable #
###################################
class TempAnnealingSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        # Print number of cells and check that steppable is called at start of simulation
        print(f'Number of cells: {self.cell_list.inventory.getCellInventorySize()}')
        print("TempAnnealingSteppable")

    def step(self, mcs):
        # Every step, temperature is printed out and mcs is matched against several cases in which
        # temperature is changed
        global pottstemp
        print(f'Pottstemp (steppable): {pottstemp}')
        # 1st cycle: during the first 499 steps the temperature is set at 10 in the main function in
        # the homo_morphospace_singleSim script. At step 500, temperature is changed to 500. We are currently
        # working with a temperature of 500 because we want to be able to clearly see when the simulation's
        # behaviour changes. After 1000 steps, the 'cool-down' proccess begins, where temperature is slowly
        # decreased. After 4000 steps the temperature is set again to 10, in order to stabilize the pattern.
        match mcs:
            case 500:
                pottstemp = 500
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 1500 and mcs <= 3000 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 2.00
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 3000 and mcs <= 4000 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 1.50
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 4000 and mcs < 4500 and mcs % 100 == 0:
                pottstemp = 10
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
        # 2nd cycle: after 500 steps of stabilizing at a temperature of 10, a second cycle is repeated
        # where the temperature is increased again to 500, and after a 1000 steps slowly decreased, until
        # set again to 10.
            case 4500:
                pottstemp = 500
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 5500 and mcs <= 7000 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 2.00
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 7000 and mcs <= 8000 and mcs % 10 == 0:
                pottstemp = float(pottstemp) - 1.50
                self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)
                print(f'Step:{mcs}, changed temp to {pottstemp}')
            case _ if mcs > 8000 and mcs % 100 == 0:
                pottstemp = 10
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