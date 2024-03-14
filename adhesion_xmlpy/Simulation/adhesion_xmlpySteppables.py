from cc3d.core.PySteppables import *
import numpy as np

class adhesion_xmlpySteppable(SteppableBasePy):

    def __init__(self, frequency=1):

        SteppableBasePy.__init__(self,frequency)

    def start(self):
        """
        Called before MCS=0 while building the initial simulation
        """
        adhenergy = self.external_input

    def step(self, mcs):
        """
        Called every frequency MCS while executing the simulation
        
        :param mcs: current Monte Carlo step
        """
        
        if mcs == 50:
            Jmm = self.get_xml_element('Jmm')
            Jmm.cdata = 0.0
            Jma = self.get_xml_element('Jma')
            Jma.cdata = 0.0
            Jmb = self.get_xml_element('Jmb')
            Jmb.cdata = 0.0
            Jaa = self.get_xml_element('Jaa')
            Jaa.cdata = adhenergy[0]
            Jab = self.get_xml_element('Jab')
            Jab.cdata = adhenergy[1]
            Jbb = self.get_xml_element('Jbb')
            Jbb.cdata = adhenergy[2]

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
