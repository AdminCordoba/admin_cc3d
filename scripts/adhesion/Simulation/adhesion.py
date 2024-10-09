
from cc3d import CompuCellSetup
        

from adhesionSteppables import adhesionSteppable

CompuCellSetup.register_steppable(steppable=adhesionSteppable(frequency=1))


CompuCellSetup.run()
