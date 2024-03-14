
from cc3d import CompuCellSetup
        

from adhesion_xmlpySteppables import adhesion_xmlpySteppable

CompuCellSetup.register_steppable(steppable=adhesion_xmlpySteppable(frequency=1))


CompuCellSetup.run()
