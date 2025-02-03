from cc3d import CompuCellSetup        

from SimulatedAnnealing_Sort_demoSteppables import SimulatedAnnealing_Sort_demoSteppable
CompuCellSetup.register_steppable(steppable=SimulatedAnnealing_Sort_demoSteppable(frequency=1))


        
from SimulatedAnnealing_Sort_demoSteppables import TempAnnealingSteppable
CompuCellSetup.register_steppable(steppable=TempAnnealingSteppable(frequency=1))

CompuCellSetup.run()
