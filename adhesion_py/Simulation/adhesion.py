
def configure_simulation():

    from cc3d.core.XMLUtils import ElementCC3D
    
    CompuCell3DElmnt=ElementCC3D("CompuCell3D",{"Revision":"0","Version":"4.4.0"})
    
    MetadataElmnt=CompuCell3DElmnt.ElementCC3D("Metadata")
    
    # Basic properties simulation
    MetadataElmnt.ElementCC3D("NumberOfProcessors",{},"1")
    MetadataElmnt.ElementCC3D("DebugOutputFrequency",{},"10")
    # MetadataElmnt.ElementCC3D("NonParallelModule",{"Name":"Potts"})
    
    PottsElmnt=CompuCell3DElmnt.ElementCC3D("Potts")
    
    # Basic properties of CPM (GGH) algorithm
    PottsElmnt.ElementCC3D("Dimensions",{"x":"256","y":"256","z":"1"})
    PottsElmnt.ElementCC3D("Steps",{},"100000")
    PottsElmnt.ElementCC3D("Temperature",{},"10.0")
    PottsElmnt.ElementCC3D("NeighborOrder",{},"1")
    
    PluginElmnt=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"CellType"})
    
    # Listing all cell types in the simulation
    PluginElmnt.ElementCC3D("CellType",{"TypeId":"0","TypeName":"Medium"})
    PluginElmnt.ElementCC3D("CellType",{"TypeId":"1","TypeName":"A"})
    PluginElmnt.ElementCC3D("CellType",{"TypeId":"2","TypeName":"B"})
    
    PluginElmnt_1=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"Volume"})
    PluginElmnt_1.ElementCC3D("VolumeEnergyParameters",{"CellType":"A","LambdaVolume":"2.0","TargetVolume":"50"})
    PluginElmnt_1.ElementCC3D("VolumeEnergyParameters",{"CellType":"B","LambdaVolume":"2.0","TargetVolume":"50"})
    
    PluginElmnt_2=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"Surface"})
    PluginElmnt_2.ElementCC3D("SurfaceEnergyParameters",{"CellType":"A","LambdaSurface":"2.0","TargetSurface":"50"})
    PluginElmnt_2.ElementCC3D("SurfaceEnergyParameters",{"CellType":"B","LambdaSurface":"2.0","TargetSurface":"50"})
    
    PluginElmnt_3=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"CenterOfMass"})
    
    # Module tracking center of mass of each cell
    
    PluginElmnt_4=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"NeighborTracker"})
    
    # Module tracking neighboring cells of each cell
    
    PluginElmnt_5=CompuCell3DElmnt.ElementCC3D("Plugin",{"Name":"Contact"})
    # Specification of adhesion energies
    PluginElmnt_5.ElementCC3D("Energy",{"Type1":"Medium","Type2":"Medium"},"10.0")
    PluginElmnt_5.ElementCC3D("Energy",{"Type1":"Medium","Type2":"A"},"10.0")
    PluginElmnt_5.ElementCC3D("Energy",{"Type1":"Medium","Type2":"B"},"10.0")
    PluginElmnt_5.ElementCC3D("Energy",{"Type1":"A","Type2":"A"},"10.0")
    PluginElmnt_5.ElementCC3D("Energy",{"Type1":"A","Type2":"B"},"10.0")
    PluginElmnt_5.ElementCC3D("Energy",{"Type1":"B","Type2":"B"},"10.0")
    PluginElmnt_5.ElementCC3D("NeighborOrder",{},"4")
    
    SteppableElmnt=CompuCell3DElmnt.ElementCC3D("Steppable",{"Type":"UniformInitializer"})
    
    # Initial layout of cells in the form of rectangular slab
    RegionElmnt=SteppableElmnt.ElementCC3D("Region")
    RegionElmnt.ElementCC3D("BoxMin",{"x":"51","y":"51","z":"0"})
    RegionElmnt.ElementCC3D("BoxMax",{"x":"204","y":"204","z":"1"})
    RegionElmnt.ElementCC3D("Gap",{},"0")
    RegionElmnt.ElementCC3D("Width",{},"7")
    RegionElmnt.ElementCC3D("Types",{},"A,B")


    CompuCellSetup.setSimulationXMLDescription(CompuCell3DElmnt)    

    


        
    CompuCellSetup.setSimulationXMLDescription(CompuCell3DElmnt)

            
from cc3d import CompuCellSetup
        

configure_simulation()            

            

from adhesionSteppables import adhesionSteppable

CompuCellSetup.register_steppable(steppable=adhesionSteppable(frequency=1))


CompuCellSetup.run()
