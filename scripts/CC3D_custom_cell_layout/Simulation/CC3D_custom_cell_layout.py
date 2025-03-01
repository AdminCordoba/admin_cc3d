from cc3d import CompuCellSetup

from CC3D_custom_cell_layoutSteppables import CC3D_custom_cell_layoutSteppable

CompuCellSetup.register_steppable(steppable=CC3D_custom_cell_layoutSteppable(frequency=1))

CompuCellSetup.run()
