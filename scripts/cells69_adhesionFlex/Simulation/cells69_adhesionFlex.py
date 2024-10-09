from cc3d import CompuCellSetup        

from cells69_adhesionFlexSteppables import cells69_adhesionFlexSteppable
CompuCellSetup.register_steppable(steppable=cells69_adhesionFlexSteppable(frequency=1))

CompuCellSetup.run()
