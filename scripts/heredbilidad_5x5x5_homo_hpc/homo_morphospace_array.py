import os
import sys

import pandas as pd

from cc3d.core.PyCoreSpecs import Metadata, PottsCore
from cc3d.core.PyCoreSpecs import CellTypePlugin, VolumePlugin, SurfacePlugin
from cc3d.core.PyCoreSpecs import ContactPlugin, ConnectivityGlobalPlugin
from cc3d.core.PyCoreSpecs import PIFInitializer
from cc3d.core.PySteppables import *
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService

from adhvalues import combs
from explicit_cycles_annealing import TempAnnealingSteppable, num_cells
from cc3d_homo_config import (
    SCRIPT_DIR, PIF_HOMO, BASE_OUTPUT_DIR, NUM_STEPS, NUM_CORES, DIM_X, DIM_Y,
    REPLICATES_PER_COMBO, ROLES,
)

os.chdir(SCRIPT_DIR)


def combo_dir(jaa, jab, jbb):
    return os.path.join(BASE_OUTPUT_DIR, f"heritability_5x5x5_{jaa}_{jab}_{jbb}")


def combo_is_done(out_dir, finish_csv_name):
    """True si existe el CSV final con REPLICATES_PER_COMBO filas."""
    csv_path = os.path.join(out_dir, finish_csv_name)
    if not os.path.isfile(csv_path):
        return False
    try:
        return len(pd.read_csv(csv_path)) == REPLICATES_PER_COMBO
    except Exception:
        return False


def run_one_sim(jaa, jab, jbb, out_dir, file_prefix, replicate):
    specs = [
        Metadata(num_processors=NUM_CORES),
        PottsCore(dim_x=DIM_X, dim_y=DIM_Y, neighbor_order=1,
                  boundary_x="NoFlux", boundary_y="NoFlux",
                  fluctuation_amplitude=10),
    ]

    cell_types = ["a", "b"]
    specs.append(CellTypePlugin(*cell_types))

    volume_specs = VolumePlugin()
    for ct in cell_types:
        volume_specs.param_new(ct, target_volume=50, lambda_volume=2)
    specs.append(volume_specs)

    surface_specs = SurfacePlugin()
    for ct in cell_types:
        surface_specs.param_new(ct, target_surface=28, lambda_surface=2)
    specs.append(surface_specs)

    contact_specs = ContactPlugin(neighbor_order=2)
    contact_specs.param_new(type_1="Medium", type_2="a", energy=200)
    contact_specs.param_new(type_1="Medium", type_2="b", energy=200)
    contact_specs.param_new(type_1="a", type_2="a", energy=jaa)
    contact_specs.param_new(type_1="a", type_2="b", energy=jab)
    contact_specs.param_new(type_1="b", type_2="b", energy=jbb)
    specs.append(contact_specs)

    connect_specs = ConnectivityGlobalPlugin(fast=True)
    for ct in cell_types:
        connect_specs.cell_type_append(ct)
    specs.append(connect_specs)

    specs.append(PIFInitializer(pif_name=PIF_HOMO))

    cc3d_sim = CC3DSimService()
    cc3d_sim.register_specs(specs)
    cc3d_sim.register_steppable(steppable=TempAnnealingSteppable, frequency=1)
    cc3d_sim.run()
    cc3d_sim.init()
    cc3d_sim.start()

    for _ in range(NUM_STEPS):
        cc3d_sim.step()

    cc3d_sim.store_lattice_snapshot(
        output_dir_name=out_dir,
        output_file_core_name=f"{file_prefix}_{replicate:03d}")

    cc3d_sim.finish()


if __name__ == "__main__":
    # Uso: python homo_morphospace_array.py <parents|children> [indice]
    # Bajo Slurm el indice viene de SLURM_ARRAY_TASK_ID.
    if len(sys.argv) < 2 or sys.argv[1] not in ROLES:
        raise SystemExit(
            f"Uso: python homo_morphospace_array.py <{'|'.join(ROLES)}> [indice]")
    role = sys.argv[1]

    if "SLURM_ARRAY_TASK_ID" in os.environ:
        combo_idx = int(os.environ["SLURM_ARRAY_TASK_ID"])
    elif len(sys.argv) > 2:
        combo_idx = int(sys.argv[2])
    else:
        raise SystemExit("Falta el indice de combo (SLURM_ARRAY_TASK_ID o argumento).")

    file_prefix = ROLES[role]["prefix"]
    finish_csv_name = ROLES[role]["finish_csv"]

    jaa, jab, jbb = combs[combo_idx]
    out_dir = combo_dir(jaa, jab, jbb)

    if combo_is_done(out_dir, finish_csv_name):
        print(f"Combo {combo_idx} ({role}): ya estaba completo, se omite.")
        sys.exit(0)

    os.makedirs(out_dir, exist_ok=True)
    print(f"Combo {combo_idx}: jaa={jaa}, jab={jab}, jbb={jbb} ({role})")

    for replicate in range(REPLICATES_PER_COMBO):
        run_one_sim(jaa, jab, jbb, out_dir, file_prefix, replicate)
        print(f"  replica {replicate + 1}/{REPLICATES_PER_COMBO} lista", flush=True)

    # num_cells acumula un valor por cada cc3d_sim.finish(), en orden.
    finish_df = pd.DataFrame({
        "replicate": list(range(REPLICATES_PER_COMBO)),
        "num_finishing_cells": num_cells,
    })
    finish_df.to_csv(os.path.join(out_dir, finish_csv_name), index=False)
