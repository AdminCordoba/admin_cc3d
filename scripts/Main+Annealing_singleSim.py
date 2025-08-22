from cc3d.core.PySteppables import *
from cc3d.core.PyCoreSpecs import *
from cc3d.core.PyCoreSpecs import Metadata, PottsCore
from cc3d.core.PyCoreSpecs import CellTypePlugin, VolumePlugin, SurfacePlugin
from cc3d.core.PyCoreSpecs import ContactPlugin, ConnectivityGlobalPlugin
from cc3d.core.PyCoreSpecs import BlobInitializer, PIFInitializer
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService
from tqdm.auto import trange

# Given that having the annealing module and the main script separated doesn't make the temperature change,
# I tried putting both of them within the same script, which is what is done here.
num_steps = 10000

def main(jaa, jab, jbb):
    ###############
    # Basic setup #
    ###############
    # Start a list of core specs that define the simulation by specifying a two-dimensional simulation
    # with a 100x100 lattice, first-order Potts neighborhood, a non periodic boundary and a standard
    # temperature.
    dim_x = dim_y = 100
    specs = [
        Metadata(num_processors=8),
        PottsCore(dim_x=dim_x,
                  dim_y=dim_y,
                  neighbor_order=1,
                  boundary_x="NoFlux",
                  boundary_y="NoFlux",
                  fluctuation_amplitude=10)
    ]

    ##############
    # Cell Types #
    ##############
    # Define two cell types.
    cell_types = ["a", "b"]
    specs.append(CellTypePlugin(*cell_types))

    #####################
    # Volume Constraint #
    #####################
    # Assign a volume constraint to all cell types.
    volume_specs = VolumePlugin()
    for ct in cell_types:
        volume_specs.param_new(ct, target_volume=50, lambda_volume=1)
    specs.append(volume_specs)

    #####################
    # Surface Constraint #
    #####################
    # Assign a surface constraint to all cell types, so that in combination with volume constraint, we
    # 'push' the cells to a round form. Not currently in use, while we figure out the annealing proccess.
    # surface_specs = SurfacePlugin()
    # for ct in cell_types:
    #     surface_specs.param_new(ct, target_surface=20, lambda_surface=1)
    # specs.append(surface_specs)

    ############
    # Adhesion #
    ############
    # Assign adhesion variables to all cell-type interactions.
    contact_specs = ContactPlugin(neighbor_order=2)
    contact_specs.param_new(type_1="Medium", type_2="a", energy=200)
    contact_specs.param_new(type_1="Medium", type_2="b", energy=200)
    contact_specs.param_new(type_1="a", type_2="a", energy=jaa)
    contact_specs.param_new(type_1="a", type_2="b", energy=jab)
    contact_specs.param_new(type_1="b", type_2="b", energy=jbb)
    specs.append(contact_specs)

    ###########################
    # Connectivity constraint #
    ###########################
    # Connectivity plugin keeps cells cohesive, meaning that pixels of the same cell don't separate.
    connect_specs = ConnectivityGlobalPlugin(fast=True)
    connect_specs.cell_type_append("a")
    connect_specs.cell_type_append("b")
    specs.append(connect_specs)

    ####################################
    # Cell Distribution Initialization #
    ####################################
    # Initialize cells over the entire domain. We are using Blob-initializer right now, but we have tried
    # uniform and PIF initializer before.
    init_specs = BlobInitializer()
    init_specs.region_new(gap=0, width=8, radius=40, center=(50,50,0), cell_types=["a", "b"])
    specs.append(init_specs)
    # init_specs.region_new(width=10, pt_min=(0,0,0), pt_max=(dim_x, dim_y, 1), cell_types=["a", "b"])
    # init_specs = PIFInitializer(pif_name='/home/admincordoba/Documents/Adhesividad/scripts/experiment.pif')

    #####################
    # Simulation Launch #
    #####################
    # Initialize a CC3D simulation service instance, register all simulation specification and print
    # temperature at the start of simulation.
    cc3d_sim = CC3DSimService()
    cc3d_sim.register_specs(specs)
    cc3d_sim.run()
    cc3d_sim.init()
    cc3d_sim.start()
    print('Pottstemp:' + str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))

    #################
    # Visualization #
    #################
    # Show a single frame to visualize simulation data as it is generated.
    cc3d_sim.visualize()

    #############
    # Execution #
    #############
    # Wait for the user to trigger execution
    input('Press any key to continue...')

    # Check current temperature, match mcs against cases in which temperature is altered and execute
    # num_steps.
    for mcs in trange(num_steps, desc=f'Simulation {jaa}, {jab}, {jbb}'):
        print('Pottstemp:' + str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))
        # 1st cycle: during the first 499 steps the temperature is set at 10. At step 500, temperature is 
        # changed to 500. We are currently working with a temperature of 500 because we want to be able to 
        # clearly see when the simulation's behaviour changes. After 1000 steps, the 'cool-down' proccess 
        # begins, where temperature is slowly decreased. After 4000 steps the temperature is set again to 10,
        # in order to stabilize the pattern.
        match mcs:
            case 500:
                anntemp = 500
                specs[1].__dict__['spec_dict']['fluctuation_amplitude']=anntemp
                print('Step:' + str(mcs) + ', changed temp to '+ str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))
            case _ if mcs > 1500 and mcs <= 3000 and mcs % 10 == 0:
                anntemp = float(anntemp) - 2.00
                specs[1].__dict__['spec_dict']['fluctuation_amplitude']=anntemp
                print('Step:' + str(mcs) + ', changed temp to '+ str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))
            case _ if mcs > 3000 and mcs <= 4000 and mcs % 10 == 0:
                anntemp = float(anntemp) - 1.50
                specs[1].__dict__['spec_dict']['fluctuation_amplitude']=anntemp
                print('Step:' + str(mcs) + ', changed temp to '+ str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))
            case _ if mcs > 4000 and mcs < 4500 and mcs % 100 == 0:
                anntemp = 10
                specs[1].__dict__['spec_dict']['fluctuation_amplitude']=anntemp
                print('Step:' + str(mcs) + ', changed temp to '+ str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))
        # 2nd cycle: after 500 steps of stabilizing at a temperature of 10, a second cycle is repeated
        # where the temperature is increased again to 500, and after a 1000 steps slowly decreased, until
        # set again to 10.
            case 4500:
                anntemp = 500
                specs[1].__dict__['spec_dict']['fluctuation_amplitude']=anntemp
                print('Step:' + str(mcs) + ', changed temp to '+ str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))
            case _ if mcs > 5500 and mcs <= 7000 and mcs % 10 == 0:
                anntemp = float(anntemp) - 2.00
                specs[1].__dict__['spec_dict']['fluctuation_amplitude']=anntemp
                print('Step:' + str(mcs) + ', changed temp to '+ str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))
            case _ if mcs > 7000 and mcs <= 8000 and mcs % 10 == 0:
                anntemp = float(anntemp) - 1.50
                specs[1].__dict__['spec_dict']['fluctuation_amplitude']=anntemp
                print('Step:' + str(mcs) + ', changed temp to '+ str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))
            case _ if mcs > 8000 and mcs % 100 == 0:
                anntemp = 10
                specs[1].__dict__['spec_dict']['fluctuation_amplitude']=anntemp
                print('Step:' + str(mcs) + ', changed temp to '+ str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))
        cc3d_sim.step()

    #####################
    # Finish simulation #
    #####################
    cc3d_sim.finish()

# Execute simulation with given ahdesion values (jaa, jab, jbb)
if __name__ == '__main__':
    main(10, 80, 10)

# I still haven't mannaged to print the number of cells in this script
# print(f'Number of cells: {self.cell_list.inventory.getCellInventorySize()}')