import os
import random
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
    REPLICATES_PER_ROW, CHECKERBOARD_CSV, LOCAL_SCRATCH_DIR,
    CHILDREN_FINISH_CSV,
)
from cc3d_paths import row_output_dir, row_is_done

os.chdir(SCRIPT_DIR)

hetero_adh_df = pd.read_csv(ADH_VALUES_CSV)

CELL_TYPE_A = ["a1", "a2"]
CELL_TYPE_B = ["b1", "b2"]


def make_f1_pif(row_idx, replicate):
    """
    Construye un tablero F1 aleatorio y lo escribe en un archivo PIF cuyo
    nombre es unico por (row_idx, replicate).

    IMPORTANTE (concurrencia): la version anterior de este paso siempre
    escribia al mismo archivo fijo ('checkerboard_2alleles_f1.pif'). Eso
    era seguro corriendo en serie en la laptop, pero en el cluster varias
    tareas del array (y, dentro de cada tarea, 100 replicas) corren en
    paralelo -> dos simulaciones podrian pisarse el archivo la una a la
    otra a mitad de escritura/lectura. Por eso el nombre incluye row_idx
    y replicate, y se borra al terminar esa simulacion.

    IMPORTANTE (I/O): este .pif solo le sirve a ESTA simulacion y se borra
    de inmediato, asi que no tiene caso que viaje por NFS. Se escribe en
    LOCAL_SCRATCH_DIR (tipicamente /dev/shm, memoria del propio nodo) en
    vez de SCRIPT_DIR (que esta en /home, montado por NFS desde n001).
    Con 100 replicas por tarea y varias tareas concurrentes, esto le quita
    trafico de red innecesario al NFS.
    """
    board = pd.read_csv(CHECKERBOARD_CSV, header=None)

    a_cells = random.choices(CELL_TYPE_A, weights=[1, 1], k=32)
    b_cells = random.choices(CELL_TYPE_B, weights=[1, 1], k=32)

    f1 = [a_cells[0:2], b_cells[0:2], a_cells[2:4], b_cells[2:4],
          b_cells[4:6], a_cells[4:6], b_cells[6:8], a_cells[6:8],
          a_cells[8:10], b_cells[8:10], a_cells[10:12], b_cells[10:12],
          b_cells[12:14], a_cells[12:14], b_cells[14:16], a_cells[14:16],
          a_cells[16:18], b_cells[16:18], a_cells[18:20], b_cells[18:20],
          b_cells[20:22], a_cells[20:22], b_cells[22:24], a_cells[22:24],
          a_cells[24:26], b_cells[24:26], a_cells[26:28], b_cells[26:28],
          b_cells[28:30], a_cells[28:30], b_cells[30:32], a_cells[30:32]]
    f1 = [item for sublist in f1 for item in sublist]
    board.iloc[:, 1] = f1

    pif_path = os.path.join(LOCAL_SCRATCH_DIR, f"checkerboard_2alleles_f1_{row_idx}_{replicate:03d}.pif")
    board.to_csv(pif_path, sep=" ", index=False, header=False)
    return pif_path


def run_one_sim(row, row_idx, replicate, out_dir):
    a1a1, a1a2, a2a2, a1b1, a1b2, a2b1, a2b2, b1b1, b1b2, b2b2 = (
        row.a1a1, row.a1a2, row.a2a2, row.a1b1, row.a1b2, row.a2b1, row.a2b2,
        row.b1b1, row.b1b2, row.b2b2,
    )

    pif_path = make_f1_pif(row_idx, replicate)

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
    specs.append(PIFInitializer(pif_name=pif_path))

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
        output_file_core_name=f"sim_child_{replicate:03d}")

    #####################
    # Finish simulation #
    #####################
    cc3d_sim.finish()

    os.remove(pif_path)  # archivo temporal por replica, ya no se necesita


if __name__ == "__main__":
    if "SLURM_ARRAY_TASK_ID" in os.environ:
        row_idx = int(os.environ["SLURM_ARRAY_TASK_ID"])
    elif len(sys.argv) > 1:
        row_idx = int(sys.argv[1])
    else:
        raise SystemExit(
            "No se encontro SLURM_ARRAY_TASK_ID ni un indice por argumento. "
            "Corre esto via sbatch --array=..., o pasa un indice: "
            "python hetero_morphospace_f1_array.py 0"
        )

    row = hetero_adh_df.iloc[row_idx]

    if row_is_done(row, row_idx, CHILDREN_FINISH_CSV):
        print(f"Tarea {row_idx}: ya estaba completa, se omite.")
        sys.exit(0)

    out_dir = row_output_dir(row, row_idx)

    # 100 simulaciones "hijo" (F1) para esta misma fila de hetero_adh_df.
    for replicate in range(REPLICATES_PER_ROW):
        run_one_sim(row, row_idx, replicate, out_dir)

    finish_df = pd.DataFrame({
        "replicate": list(range(REPLICATES_PER_ROW)),
        "num_finishing_cells": num_cells,
    })
    finish_df.to_csv(os.path.join(out_dir, CHILDREN_FINISH_CSV), index=False)
