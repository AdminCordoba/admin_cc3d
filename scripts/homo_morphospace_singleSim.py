import os
from cc3d.core.PyCoreSpecs import Metadata, PottsCore
from cc3d.core.PyCoreSpecs import CellTypePlugin, VolumePlugin, SurfacePlugin
from cc3d.core.PyCoreSpecs import ContactPlugin, ConnectivityGlobalPlugin
from cc3d.core.PyCoreSpecs import PIFInitializer
from cc3d.core.PySteppables import *
from explicit_cycles_annealing import TempAnnealingSteppable
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService
from tqdm.auto import trange

os.chdir('/home/admincordoba/Documents/Adhesividad/scripts')
#output_dir = '/home/admincordoba/Documents/Adhesividad/Output'

num_steps = 20500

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
        volume_specs.param_new(ct, target_volume=50, lambda_volume=2)
    specs.append(volume_specs)

    #####################
    # Surface Constraint #
    #####################
    # Assign a surface constraint to all cell types, so that in combination with volume constraint, we
    # 'push' the cells to a round form.
    surface_specs = SurfacePlugin()
    for ct in cell_types:
        surface_specs.param_new(ct, target_surface=28, lambda_surface=2)
    specs.append(surface_specs)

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
    # Initialize cells over the entire domain.
    init_specs = PIFInitializer(pif_name='checkerboard.pif')
    specs.append(init_specs)
    # init_specs.region_new(gap=0, width=8, radius=40, center=(50,50,0), cell_types=["a", "b"])
    # init_specs.region_new(width=10, pt_min=(0,0,0), pt_max=(dim_x, dim_y, 1), cell_types=["a", "b"])

    #####################
    # Simulation Launch #
    #####################
    # Initialize a CC3D simulation service instance and register all simulation specification.
    cc3d_sim = CC3DSimService()
    cc3d_sim.register_specs(specs)
    cc3d_sim.register_steppable(steppable=TempAnnealingSteppable, frequency=1)
    cc3d_sim.run()
    cc3d_sim.init()
    cc3d_sim.start()

    #############
    # Execution #
    #############
    # Execute num_steps and check current temperature
    for _ in trange(num_steps, desc=f'Simulation {jaa}, {jab}, {jbb}'):
        cc3d_sim.step()
        # print('Pottstemp (main script):' + str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))

    ################
    # Data Storage #
    ################
    # Store the final cell-id and cell-type positions. Currently not in use, until annealing is figured out.
    # cc3d_sim.store_lattice_snapshot(
    #     output_dir_name=output_dir,
    #     output_file_core_name=f'sim_{jaa}_{jab}_{jbb}')

    #################
    # Visualization #
    #################
    # Show a single frame to visualize simulation data as it is generated. In this case only last step will
    # be visualized.
    cc3d_sim.visualize()

    # Wait for the user to stop simulation.
    input('Press any key to continue...')

    #####################
    # Finish simulation #
    #####################
    cc3d_sim.finish()

# Execute simulation with given ahdesion values (jaa, jab, jbb)
if __name__ == '__main__':
    main(50, 100, 50)