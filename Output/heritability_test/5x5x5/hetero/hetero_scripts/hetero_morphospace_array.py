import os
import sys

import pandas as pd

from cc3d.core.PyCoreSpecs import Metadata, PottsCore
from cc3d.core.PyCoreSpecs import CellTypePlugin, VolumePlugin, SurfacePlugin
from cc3d.core.PyCoreSpecs import ContactPlugin, ConnectivityGlobalPlugin
from cc3d.core.PyCoreSpecs import PIFInitializer
from cc3d.core.PySteppables import *
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService

from explicit_cycles_annealing import TempAnnealingSteppable, num_cells
from cc3d_config import (
    SCRIPT_DIR, ADH_VALUES_CSV, NUM_STEPS, NUM_CORES, DIM_X, DIM_Y,
    REPLICATES_PER_ROW, PIF_TEMPLATE, PARENTS_FINISH_CSV,
)
from cc3d_paths import row_output_dir, row_is_done

os.chdir(SCRIPT_DIR)

# hetero_adh_df se lee de un CSV generado UNA sola vez por
# generate_hetero_adh_df.py. NUNCA usar `from gamma import hetero_adh_df`
# aqui: eso vuelve a correr el muestreo gamma cada vez que este script
# se ejecuta (era el bug del batch anterior).
hetero_adh_df = pd.read_csv(ADH_VALUES_CSV)


def run_one_sim(row, replicate, out_dir):
    a1a1, a1a2, a2a2, a1b1, a1b2, a2b1, a2b2, b1b1, b1b2, b2b2 = (
        row.a1a1, row.a1a2, row.a2a2, row.a1b1, row.a1b2, row.a2b1, row.a2b2,
        row.b1b1, row.b1b2, row.b2b2,
    )

    ###############
    # Basic setup #
    ###############
    specs = [
        Metadata(num_processors=NUM_CORES),
        PottsCore(dim_x=DIM_X, dim_y=DIM_Y, neighbor_order=1,
                  boundary_x="NoFlux", boundary_y="NoFlux",
                  fluctuation_amplitude=10),
    ]

    ##############
    # Cell Types #
    ##############
    cell_types = ["a1", "a2", "b1", "b2"]
    specs.append(CellTypePlugin(*cell_types))

    #####################
    # Volume Constraint #
    #####################
    volume_specs = VolumePlugin()
    for ct in cell_types:
        volume_specs.param_new(ct, target_volume=50, lambda_volume=2)
    specs.append(volume_specs)

    #####################
    # Surface Constraint #
    #####################
    surface_specs = SurfacePlugin()
    for ct in cell_types:
        surface_specs.param_new(ct, target_surface=28, lambda_surface=2)
    specs.append(surface_specs)

    ############
    # Adhesion #
    ############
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
    connect_specs = ConnectivityGlobalPlugin(fast=True)
    for ct in cell_types:
        connect_specs.cell_type_append(ct)
    specs.append(connect_specs)

    ####################################
    # Cell Distribution Initialization #
    ####################################
    specs.append(PIFInitializer(pif_name=PIF_TEMPLATE))

    #####################
    # Simulation Launch #
    #####################
    cc3d_sim = CC3DSimService()
    cc3d_sim.register_specs(specs)
    cc3d_sim.register_steppable(steppable=TempAnnealingSteppable, frequency=1)
    cc3d_sim.run()
    cc3d_sim.init()
    cc3d_sim.start()

    #############
    # Execution #
    #############
    for _ in range(NUM_STEPS):
        cc3d_sim.step()

    ################
    # Data Storage #
    ################
    cc3d_sim.store_lattice_snapshot(
        output_dir_name=out_dir,
        output_file_core_name=f"sim_parent_{replicate:03d}")

    #####################
    # Finish simulation #
    #####################
    cc3d_sim.finish()


if __name__ == "__main__":
    # El indice de fila viene de SLURM_ARRAY_TASK_ID (job array). Para
    # probar fuera de Slurm, se puede pasar como argumento de linea de
    # comandos: python hetero_morphospace_array.py 0
    if "SLURM_ARRAY_TASK_ID" in os.environ:
        row_idx = int(os.environ["SLURM_ARRAY_TASK_ID"])
    elif len(sys.argv) > 1:
        row_idx = int(sys.argv[1])
    else:
        raise SystemExit(
            "No se encontro SLURM_ARRAY_TASK_ID ni un indice por argumento. "
            "Corre esto via sbatch --array=..., o pasa un indice: "
            "python hetero_morphospace_array.py 0"
        )

    row = hetero_adh_df.iloc[row_idx]

    if row_is_done(row, row_idx, PARENTS_FINISH_CSV):
        print(f"Tarea {row_idx}: ya estaba completa, se omite.")
        sys.exit(0)

    out_dir = row_output_dir(row, row_idx)

    # 100 simulaciones "padre" para esta fila de hetero_adh_df.
    for replicate in range(REPLICATES_PER_ROW):
        run_one_sim(row, replicate, out_dir)

    # num_cells (de explicit_cycles_annealing) acumula un valor por cada
    # cc3d_sim.finish(), en orden -> queda con REPLICATES_PER_ROW elementos.
    finish_df = pd.DataFrame({
        "replicate": list(range(REPLICATES_PER_ROW)),
        "num_finishing_cells": num_cells,
    })

    finish_df.to_csv(os.path.join(out_dir, PARENTS_FINISH_CSV), index=False)
