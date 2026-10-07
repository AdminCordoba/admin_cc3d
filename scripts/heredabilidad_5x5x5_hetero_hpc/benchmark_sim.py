"""
Simulacion CC3D minima e instrumentada con tiempo, reutilizada por
benchmark_num_processors.py y benchmark_single_task.py. Es la misma
configuracion fisica (celltypes, volumen, superficie, adhesion,
conectividad) que hetero_morphospace_array.py, parametrizada por
num_processors y num_steps para poder variarlos en los benchmarks.
"""

import time

from cc3d.core.PyCoreSpecs import Metadata, PottsCore
from cc3d.core.PyCoreSpecs import CellTypePlugin, VolumePlugin, SurfacePlugin
from cc3d.core.PyCoreSpecs import ContactPlugin, ConnectivityGlobalPlugin
from cc3d.core.PyCoreSpecs import PIFInitializer
from cc3d.core.PySteppables import *
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService

from explicit_cycles_annealing import TempAnnealingSteppable
from cc3d_config import DIM_X, DIM_Y, PIF_TEMPLATE


def run_timed_sim(row, num_processors, num_steps, out_dir, tag):
    a1a1, a1a2, a2a2, a1b1, a1b2, a2b1, a2b2, b1b1, b1b2, b2b2 = (
        row.a1a1, row.a1a2, row.a2a2, row.a1b1, row.a1b2, row.a2b1, row.a2b2,
        row.b1b1, row.b1b2, row.b2b2,
    )

    t0 = time.perf_counter()

    specs = [
        Metadata(num_processors=num_processors),
        PottsCore(dim_x=DIM_X, dim_y=DIM_Y, neighbor_order=1,
                  boundary_x="NoFlux", boundary_y="NoFlux",
                  fluctuation_amplitude=10),
    ]

    cell_types = ["a1", "a2", "b1", "b2"]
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

    connect_specs = ConnectivityGlobalPlugin(fast=True)
    for ct in cell_types:
        connect_specs.cell_type_append(ct)
    specs.append(connect_specs)

    specs.append(PIFInitializer(pif_name=PIF_TEMPLATE))

    cc3d_sim = CC3DSimService()
    cc3d_sim.register_specs(specs)
    cc3d_sim.register_steppable(steppable=TempAnnealingSteppable, frequency=1)
    cc3d_sim.run()
    cc3d_sim.init()
    cc3d_sim.start()

    for _ in range(num_steps):
        cc3d_sim.step()

    cc3d_sim.store_lattice_snapshot(
        output_dir_name=out_dir,
        output_file_core_name=f"benchmark_{tag}")

    cc3d_sim.finish()

    return time.perf_counter() - t0
