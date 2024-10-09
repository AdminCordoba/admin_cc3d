from cc3d.cpp.PlayerPython import * 
from cc3d import CompuCellSetup
from cc3d.core.PySteppables import *
import numpy as np

class cells69_adhesionFlexSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self,frequency)
        # cell-based user field to visulize the cell's adhesion molecule (ADM) density
        self.create_scalar_field_cell_level_py("ADMdensity")  

    def start(self):
        field = self.field.ADMdensity
        for cell in self.cell_list:
            # Make sure AdhesionFlex plugin is loaded. 
            # Setting adhesion molecule density using its name.
            # "lamb" is the ADM level and is defined randomly below
            lamb = 40 * np.random.random()
            self.adhesionFlexPlugin.setAdhesionMoleculeDensity(cell, "ADM", lamb)
            ADMdensity = self.adhesionFlexPlugin.getAdhesionMoleculeDensity(cell, "ADM")  # get the value back to check
            print('\tcell.id, ADMdensity:',cell.id, ADMdensity)
            field[cell] = ADMdensity  # color a user field by the density
            

    def step(self, mcs):
        # at 500 mcs, and every 100 mcs thereafter, set all the ADM levels to be the same then increase them
        if mcs >= 500 and mcs <= 1500 and mcs % 100 == 0:
            field = self.field.ADMdensity
            for cell in self.cell_list:
                # Make sure AdhesionFlex plugin is loaded. Setting adhesion molecule density using its name.
                lamb = mcs/50. - 5.
                lamb = min(lamb,40)
                self.adhesionFlexPlugin.setAdhesionMoleculeDensity(cell, "ADM", lamb)
                ADMdensity = self.adhesionFlexPlugin.getAdhesionMoleculeDensity(cell, "ADM")  # get the value back to check
                print('\tcell.id, ADMdensity:',cell.id, ADMdensity)
                field[cell] = ADMdensity  # color a user field by the density

        # at 1600 mcs re-randomize the ADM levels
        if mcs == 1600:
            field = self.field.ADMdensity
            for cell in self.cell_list:
                # Make sure AdhesionFlex plugin is loaded. 
                # Setting adhesion molecule density using its name.
                ## "lamb" is the ADM level and is defined randomly below
                #lamb = 40 * np.random.random() - 20
                #lamb = 40 * np.random.random() - 10
                lamb = 30 * np.random.random() - 10
                lamb = 20 * np.random.random() - 0
                self.adhesionFlexPlugin.setAdhesionMoleculeDensity(cell, "ADM", lamb)
                ADMdensity = self.adhesionFlexPlugin.getAdhesionMoleculeDensity(cell, "ADM")  # get the value back to check
                print('\tcell.id, ADMdensity:',cell.id, ADMdensity)
                field[cell] = ADMdensity  # color a user field by the density
 
    def finish(self):
        """
        Called after the last MCS to wrap up the simulation
        """

    def on_stop(self):
        """
        Called if the simulation is stopped before the last MCS
        """
