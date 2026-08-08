import os
from cc3d.core.PyCoreSpecs import Metadata, PottsCore
from cc3d.core.PyCoreSpecs import CellTypePlugin, VolumePlugin, SurfacePlugin
from cc3d.core.PyCoreSpecs import ContactPlugin, ConnectivityGlobalPlugin
from cc3d.core.PyCoreSpecs import PIFInitializer
from cc3d.core.PySteppables import *
from explicit_cycles_annealing import TempAnnealingSteppable, num_cells
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService
from tqdm.auto import trange
import pandas as pd
import random

os.chdir("/home/adminc/Documents/admin_cc3d/scripts")
output_dir = "/home/adminc/Documents/admin_cc3d/Output/dummy_for_tests/heritability_500/hetero"
hetero_adh_df = pd.read_csv('heteroAdh_singleSim_50.csv')
checkeboard_csv = pd.read_csv('checkerboard_2alleles_500.csv', header = None)

sims = []
sims_order = []

num_steps = 30500
sim_index = 1

def main(a1a1, a1a2, a2a2, a1b1, a1b2, a2b1, a2b2, b1b1, b1b2, b2b2):
    ###############
    # Basic setup #
    ###############
    # Start a list of core specs that define the simulation by specifying a two-dimensional simulation
    # with a 100x100 lattice, first-order Potts neighborhood, a non periodic boundary and a standard
    # temperature.
    global sim_index
    dim_x = dim_y = 256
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
    # Define two cell types and corresponding alleles.
    cell_types = ["a1", "a2", "b1", "b2"]
    specs.append(CellTypePlugin(*cell_types))

    #####################
    # Volume Constraint #
    #####################
    # Assign a volume constraint to all cells.
    volume_specs = VolumePlugin()
    for ct in cell_types:
        volume_specs.param_new(ct, target_volume=50, lambda_volume=2)
    specs.append(volume_specs)

    #####################
    # Surface Constraint #
    #####################
    # Assign a surface constraint to all cells, so that in combination with volume constraint, we
    # 'push' them to a round form.
    surface_specs = SurfacePlugin()
    for ct in cell_types:
        surface_specs.param_new(ct, target_surface=28, lambda_surface=2)
    specs.append(surface_specs)

    ############
    # Adhesion #
    ############
    # Assign adhesion variables to all allele interactions.
    contact_specs = ContactPlugin(neighbor_order=2)
    contact_specs.param_new(type_1="Medium", type_2="a1", energy=200)
    contact_specs.param_new(type_1="Medium", type_2="a2", energy=200)
    contact_specs.param_new(type_1="Medium", type_2="b1", energy=200)
    contact_specs.param_new(type_1="Medium", type_2="b2", energy=200)
    contact_specs.param_new(type_1="a1", type_2="a1", energy=a1a1)
    contact_specs.param_new(type_1="a1", type_2="a2", energy=a1a2)
    contact_specs.param_new(type_1="a2", type_2="a2", energy=a2a2)
    contact_specs.param_new(type_1="a1", type_2="b1", energy=a1b1)
    contact_specs.param_new(type_1="a1", type_2="b2", energy=a1b2)
    contact_specs.param_new(type_1="a2", type_2="b1", energy=a2b1)
    contact_specs.param_new(type_1="a2", type_2="b2", energy=a2b2)
    contact_specs.param_new(type_1="b1", type_2="b1", energy=b1b1)
    contact_specs.param_new(type_1="b1", type_2="b2", energy=b1b2)
    contact_specs.param_new(type_1="b2", type_2="b2", energy=b2b2)
    specs.append(contact_specs)

    ###########################
    # Connectivity constraint #
    ###########################
    # Connectivity plugin keeps cells cohesive, meaning that pixels of the same cell don't separate.
    connect_specs = ConnectivityGlobalPlugin(fast=True)
    connect_specs.cell_type_append("a1")
    connect_specs.cell_type_append("a2")
    connect_specs.cell_type_append("b1")
    connect_specs.cell_type_append("b2")
    specs.append(connect_specs)

    ####################################
    # Cell Distribution Initialization #
    ####################################
    # Setting new generation F1 pif file
    cell_type_a = ["a1", "a2"]
    cell_type_b = ["b1", "b2"]
    weights_a = [1, 1]
    weights_b = [1, 1]

    # a_cells_f1 = random.choices(cell_type_a, weights = weights_a, k = 32)
    # b_cells_f1 = random.choices(cell_type_b, weights = weights_b, k = 32)

    # f1 = [a_cells_f1[0:2], b_cells_f1[0:2], a_cells_f1[2:4], b_cells_f1[2:4],
    #     b_cells_f1[4:6], a_cells_f1[4:6], b_cells_f1[6:8], a_cells_f1[6:8],
    #     a_cells_f1[8:10], b_cells_f1[8:10], a_cells_f1[10:12], b_cells_f1[10:12],
    #     b_cells_f1[12:14], a_cells_f1[12:14], b_cells_f1[14:16], a_cells_f1[14:16],
    #     a_cells_f1[16:18], b_cells_f1[16:18], a_cells_f1[18:20], b_cells_f1[18:20],
    #     b_cells_f1[20:22], a_cells_f1[20:22], b_cells_f1[22:24], a_cells_f1[22:24],
    #     a_cells_f1[24:26], b_cells_f1[24:26], a_cells_f1[26:28], b_cells_f1[26:28],
    #     b_cells_f1[28:30], a_cells_f1[28:30], b_cells_f1[30:32], a_cells_f1[30:32]]
    # f1 = [item for sublist in f1 for item in sublist]

    # checkeboard_csv.iloc[:, 1] = f1

    BLOCK_SIZE = 2
    ROW_LENGTH = 23
    N_ROWS = 23          # 23 * 23 = 529
    TOTAL_LENGTH = ROW_LENGTH * N_ROWS
    CT_DENSITY = int(np.ceil(TOTAL_LENGTH/2))

    a_cells = random.choices(cell_type_a, weights=weights_a, k=CT_DENSITY)
    b_cells = random.choices(cell_type_b, weights=weights_b, k=CT_DENSITY)

    f1 = []
    a_idx = b_idx = 0
    for row in range(N_ROWS):
        row_cells = []
        label = "a" if row % 2 == 0 else "b"   # row0 starts a, row1 starts b, ...
        while len(row_cells) < ROW_LENGTH:
            remaining = ROW_LENGTH - len(row_cells)
            take = min(BLOCK_SIZE, remaining)  # last block in a row may be just 1 cell

            if label == "a":
                chunk = a_cells[a_idx:a_idx + take]
                a_idx += take
            else:
                chunk = b_cells[b_idx:b_idx + take]
                b_idx += take

            row_cells.extend(chunk)
            label = "b" if label == "a" else "a"  # flip for next block

        f1.extend(row_cells)
    f1 = f1[:TOTAL_LENGTH]  # safety trim
    checkeboard_csv.iloc[:, 1] = f1
    checkeboard_csv.to_csv('checkerboard_2alleles_f1.pif', sep=' ', index=False, header=False)
    
    # Initialize cells over the entire domain.
    init_specs = PIFInitializer(pif_name='checkerboard_2alleles_f1.pif')
    specs.append(init_specs)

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
    # Execute num_steps.
    for _ in trange(num_steps, desc=f'Simulation {a1a1}, {a1a2}, {a2a2}, {a1b1}, {a1b2}, {a2b1}, {a2b2}, {b1b1}, {b1b2}, {b2b2}'):
        cc3d_sim.step()

    ################
    # Data Storage #
    ################
    # Store the final cells positions.
    cc3d_sim.store_lattice_snapshot(
        output_dir_name=output_dir,
        output_file_core_name=f'sim_{a1a1}_{a1a2}_{a2a2}_{a1b1}_{a1b2}_{a2b1}_{a2b2}_{b1b1}_{b1b2}_{b2b2}_f1_{sim_index}')
    
    #####################
    # Finish simulation #
    #####################
    cc3d_sim.finish()

# Execute simulation with given adhesion values (jaa, jab, jbb)
# if __name__ == '__main__':
#     for m in trange(len(hetero_adh_df), desc=' Overall batch progess'):
#         for n in trange(100, desc=' Single sim batch progress'):
#             main(hetero_adh_df.iloc[m, 0], hetero_adh_df.iloc[m, 1], hetero_adh_df.iloc[m, 2],
#              hetero_adh_df.iloc[m, 3], hetero_adh_df.iloc[m, 4], hetero_adh_df.iloc[m, 5],
#              hetero_adh_df.iloc[m, 6], hetero_adh_df.iloc[m, 7], hetero_adh_df.iloc[m, 8], 
#              hetero_adh_df.iloc[m, 9])
#             sims.append(hetero_adh_df.iloc[m])
#             sims_order.append(n)
#             sim_index += 1
#         sim_index = 1

# finish_cells = {'Sim_name':sims, 'sim_id': sims_order, 'Num_finishing_cells': num_cells}
# finish_cells_df = pd.DataFrame(finish_cells)
# finish_cells_df.to_csv('hetero_finish_cells_heritability_f1.csv', index=False)

if __name__ == '__main__':
    for n in trange(100, desc=' Single sim batch progress'):
        main(hetero_adh_df.iloc[0, 0], hetero_adh_df.iloc[0, 1], hetero_adh_df.iloc[0, 2],
            hetero_adh_df.iloc[0, 3], hetero_adh_df.iloc[0, 4], hetero_adh_df.iloc[0, 5],
            hetero_adh_df.iloc[0, 6], hetero_adh_df.iloc[0, 7], hetero_adh_df.iloc[0, 8], 
            hetero_adh_df.iloc[0, 9])
        sims.append(hetero_adh_df.iloc[0])
        sims_order.append(n)
        sim_index += 1
    sim_index = 1

finish_cells = {'Sim_name':sims, 'sim_id': sims_order, 'Num_finishing_cells': num_cells}
finish_cells_df = pd.DataFrame(finish_cells)
finish_cells_df.to_csv('heritability_500_hetero_f1_finish_cells.csv', index=False)
