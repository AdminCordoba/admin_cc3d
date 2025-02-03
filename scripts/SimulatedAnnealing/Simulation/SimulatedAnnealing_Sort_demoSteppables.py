'''
Example code for doing simulated annealing.

We cycle the Potts "temperature" up and down to attempt to explore a larger configuration space.
Multiple runs of this code should be used to explore the largest possible configuration space. Since CC3D is
stochastic, each run will be different. To maximize the run-to-run difference in the initial configuration (which may 
limit the possible outcomes of the model), you may want to ensure that your starting configuration is different for each run.

Since CC3D is a "dynamics simulation" (and not an attempt to minimize energy) it never really spends time at minima, instead 
it spends time at accessible configurations within an energy band defined by the Potts "temperature".

We start with a typical Potts "temperature" of 10, jump up to 70, then slowly cycle down to zero. 
At zero "temperature" the simulation should freeze, and the pixels and cells should stop moving.

This simulation is a basci cell sorting.

We label (PottsTemp) the "Potts Temperature" in the XML file and then modify it here in the python steppable called "TempAnnealing".

Also note that to get a reasonable estimate of the system energy at a non-zero "Temperature" you likely need to average the energy 
over multiple MCS. For example, collected the energy  for every 10th MN=CS over a total time of 100 MCS and then average those values.

Also note that at high "Potts Temperature" it is easy to lose cells since the high "Temperature" can let them get squished out of existence.
'''

from cc3d.core.PySteppables import *
import numpy as np

class SimulatedAnnealing_Sort_demoSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self,frequency)

    def start(self):
        self.plot_win = self.add_new_plot_window(title='Contact Surface: CC red, CN grn, NN blu, NM yel',
                                                 x_axis_title='MonteCarlo Step (MCS)', x_scale_type='linear',
                                                 y_axis_title='Variables',   y_scale_type='linear',
                                                 grid=False)
        self.plot_win.add_plot("CCarea", style='Lines', color='red',  size=2)
        self.plot_win.add_plot("CNarea", style='Lines', color='green', size=2)
        self.plot_win.add_plot("NNarea", style='Lines', color='blue',  size=2)
        self.plot_win.add_plot("NMarea", style='Lines', color='yellow', size=2)


    def step(self, mcs):
        if mcs % 100 == 0:  # calculate the  various contact areas by type
            CCarea = 0  # Condensing to Condensing
            CNarea = 0  # Condensing to Noncondensing
            NNarea = 0  # Noncondensing to Noncondensing
            NMarea = 0  # Noncondensing to Medium
            for cell in self.cell_list_by_type(self.CONDENSING):
                for neighbor, common_surface_area in self.get_cell_neighbor_data_list(cell):
                    if neighbor:
                        if neighbor.type == self.CONDENSING:
                            CCarea += common_surface_area
                        if neighbor.type == self.NONCONDENSING:
                            CNarea += common_surface_area
                    else:
                        pass
            for cell in self.cell_list_by_type(self.NONCONDENSING):
                for neighbor, common_surface_area in self.get_cell_neighbor_data_list(cell):
                    if neighbor:
                        if neighbor.type == self.NONCONDENSING:
                            NNarea += common_surface_area
                    else:
                        NMarea += common_surface_area
                                
            # arguments are (name of the data series, x, y)
            self.plot_win.add_data_point("CCarea", mcs, CCarea)
            self.plot_win.add_data_point("CNarea", mcs, CNarea)
            self.plot_win.add_data_point("NNarea", mcs, NNarea)
            self.plot_win.add_data_point("NMarea", mcs, NMarea)
            print('mcs,CCarea,CNarea,NNarea,NMarea:',mcs,CCarea,CNarea,NNarea,NMarea)
            print('\t Counts by type C, N:',len(self.cell_list_by_type(self.CONDENSING)),len(self.cell_list_by_type(self.NONCONDENSING)))
 
    def finish(self):
        pass

    def on_stop(self):
        pass
        
class TempAnnealingSteppable(SteppableBasePy):
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        print("TempAnnealingSteppable: This function is called once before simulation")
        # plot the Potts Temperature
        self.plot_win = self.add_new_plot_window(title='Potts Temperature',
                        x_axis_title='MonteCarlo Step (MCS)',x_scale_type='linear',
                        y_axis_title='Potts Temperature', y_scale_type='linear',
                        grid=False) 
        self.plot_win.add_plot("PottsTemp", style='Lines', color='red', size=2)        
        
    def step(self, mcs):
        # cycle 1
        if mcs == 1000:
            Temp = self.get_xml_element("PottsTemp")
            Temp.cdata = 70  # change the Potts Temp to 70
            print('\t\t 1. Changed temp to:',round(Temp.cdata,2),'\n')
        if mcs > 3000 and mcs <= 6000 and mcs % 10 == 0:  
            Temp = self.get_xml_element("PottsTemp")
            Temp.cdata = float(Temp.cdata) - 0.20  # decrease the Potts Temp by 10
            print('\t\t 2. Changed temp to:',round(Temp.cdata,2),'\n')
        if mcs > 6000 and mcs <= 8000 and mcs % 10 == 0:  
            Temp = self.get_xml_element("PottsTemp")
            Temp.cdata = float(Temp.cdata) - 0.05  # decrease the Potts Temp by 1
            print('\t\t 3. Changed temp to:',round(Temp.cdata,2),'\n')
        if mcs > 8000 and mcs < 9000 and mcs % 100 == 0:  
            Temp = self.get_xml_element("PottsTemp")
            Temp.cdata = 0  # decrease the Potts Temp by 1
            print('\t\t 3. Changed temp to:',round(Temp.cdata,2),'\n')
        
        # cycle 2
        if mcs == 9000:
            Temp = self.get_xml_element("PottsTemp")
            Temp.cdata = 70  # change the Potts Temp to 100
            print('\t\t 1. Changed temp to:',round(Temp.cdata,2),'\n')
        if mcs > 11000 and mcs <= 14000 and mcs % 10 == 0:  
            Temp = self.get_xml_element("PottsTemp")
            Temp.cdata = float(Temp.cdata) - 0.20  # decrease the Potts Temp by 10
            print('\t\t 2. Changed temp to:',round(Temp.cdata,2),'\n')
        if mcs > 14000 and mcs <= 17000 and mcs % 10 == 0:  
            Temp = self.get_xml_element("PottsTemp")
            Temp.cdata = float(Temp.cdata) - 0.05  # decrease the Potts Temp by 1
            print('\t\t 3. Changed temp to:',round(Temp.cdata,2),'\n')
        if mcs > 17000 and mcs % 100 == 0:  
            Temp = self.get_xml_element("PottsTemp")
            Temp.cdata = 0  # decrease the Potts Temp by 1
            print('\t\t 3. Changed temp to:',round(Temp.cdata,2),'\n')

        # update the temperature plot
        if mcs % 10 == 0:
            Temp = self.get_xml_element("PottsTemp")
            # arguments are (name of the data series, x, y)
            self.plot_win.add_data_point("PottsTemp", mcs, float(Temp.cdata))

    def finish(self):
        # this is a good place to place writing the final results to a file.       
        return

    def on_stop(self):
        return
