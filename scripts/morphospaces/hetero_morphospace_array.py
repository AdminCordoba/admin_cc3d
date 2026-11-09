import os
import sys
from cc3d.core.PyCoreSpecs import Metadata, PottsCore
from cc3d.core.PyCoreSpecs import CellTypePlugin, VolumePlugin, SurfacePlugin
from cc3d.core.PyCoreSpecs import ContactPlugin, ConnectivityGlobalPlugin
from cc3d.core.PyCoreSpecs import PIFInitializer
from cc3d.core.PySteppables import *
from explicit_cycles_annealing import TempAnnealingSteppable, num_cells
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService
import pandas as pd

#####################################################################
# Config — ajusta estas constantes a tu estructura en el cluster    #
#####################################################################
SCRIPT_DIR = os.path.expanduser("~/cc3d_scripts")
OUTPUT_DIR = "/scratch/jessicac/same_mean_test/5x5x5"
NUM_STEPS = 30500
NUM_CORES = 8  # debe coincidir con --cpus-per-task en el .slurm
ADH_VALUES_CSV = os.path.join(SCRIPT_DIR, "hetero_adh_df.csv")

os.chdir(SCRIPT_DIR)

# Se lee de un CSV generado UNA sola vez (ver Paso 6.5 de la guía),
# en vez de "from gamma import hetero_adh_df" — así todas las tareas
# del job array usan exactamente los mismos valores de adhesión por
# fila, sin volver a muestrear la distribución gamma cada vez.
hetero_adh_df = pd.read_csv(ADH_VALUES_CSV)


def main(a1a1, a1a2, a2a2, a1b1, a1b2, a2b1, a2b2, b1b1, b1b2, b2b2, sim_index):
    ###############
    # Basic setup #
    ###############
    dim_x = dim_y = 100
    specs = [
        Metadata(num_processors=NUM_CORES),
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
    connect_specs.cell_type_append("a1")
    connect_specs.cell_type_append("a2")
    connect_specs.cell_type_append("b1")
    connect_specs.cell_type_append("b2")
    specs.append(connect_specs)

    ####################################
    # Cell Distribution Initialization #
    ####################################
    init_specs = PIFInitializer(pif_name='checkerboard_2alleles.pif')
    specs.append(init_specs)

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
        output_dir_name=OUTPUT_DIR,
        output_file_core_name=f'sim_{a1a1}_{a1a2}_{a2a2}_{a1b1}_{a1b2}_{a2b1}_{a2b2}_{b1b1}_{b1b2}_{b2b2}_{sim_index}')

    #####################
    # Finish simulation #
    #####################
    cc3d_sim.finish()


if __name__ == '__main__':
    # El índice de fila viene de SLURM_ARRAY_TASK_ID (job array).
    # Si corres el script fuera de Slurm para probar, puedes pasarlo
    # como argumento de línea de comandos: python hetero_morphospace_array.py 0
    if "SLURM_ARRAY_TASK_ID" in os.environ:
        row_idx = int(os.environ["SLURM_ARRAY_TASK_ID"])
    elif len(sys.argv) > 1:
        row_idx = int(sys.argv[1])
    else:
        raise SystemExit(
            "No se encontró SLURM_ARRAY_TASK_ID ni un índice por argumento. "
            "Corre esto vía sbatch --array=..., o pasa un índice: python hetero_morphospace_array.py 0"
        )

    row = hetero_adh_df.iloc[row_idx]
    main(row[0], row[1], row[2], row[3], row[4], row[5], row[6], row[7], row[8], row[9],
         sim_index=row_idx)

    # Un CSV pequeño por tarea (no un solo CSV compartido entre tareas,
    # para evitar que varios procesos escriban al mismo archivo a la vez)
    finish_cells_df = pd.DataFrame({
        'row_idx': [row_idx],
        'Num_finishing_cells': num_cells
    })
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    finish_cells_df.to_csv(f"{OUTPUT_DIR}/finish_cells_{row_idx}.csv", index=False)
