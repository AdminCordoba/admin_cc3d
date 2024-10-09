
from cc3d import CompuCellSetup
        

from adh_conSteppables import adh_conSteppable

CompuCellSetup.register_steppable(steppable=adh_conSteppable(frequency=1))


CompuCellSetup.run()
