from cc3d.cpp import CompuCell
from cc3d.core.PyCoreSpecs import Metadata, PottsCore
from cc3d.core.PyCoreSpecs import CellTypePlugin, VolumePlugin, ContactPlugin
from cc3d.core.PyCoreSpecs import ConnectivityGlobalPlugin, CenterOfMassPlugin
from cc3d.core.PyCoreSpecs import UniformInitializer
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService
from tqdm.auto import trange

output_dir = '/home/admincordoba/Documents/Adhesividad/Output'
# output_dir = os.path.dirname(os.path.abspath(__file__))

CompuCell.CC3DLogger.get().disableConsoleLogging()

num_steps = 10000

adhenergy = []
for jaa in range (2):
    for jab in range (2):
        for jbb in range (2):
            adhenergy.append([jaa, jab, jbb])


def main(jaa, jab, jbb):
    dim_x = dim_y = 150
    specs = [
        Metadata(num_processors=4),
        PottsCore(dim_x=dim_x,
                  dim_y=dim_y,
                  neighbor_order=8,
                  boundary_x="NoFlux",
                  boundary_y="NoFlux")
    ]

    cell_types = ["a", "b"]
    specs.append(CellTypePlugin(*cell_types))

    volume_specs = VolumePlugin()
    for ct in cell_types:
        volume_specs.param_new(ct, target_volume=50, lambda_volume=2)
    specs.append(volume_specs)

    centroid_specs = CenterOfMassPlugin()
    specs.append(centroid_specs)

    contact_specs = ContactPlugin(neighbor_order=2)
    contact_specs.param_new(type_1="Medium", type_2="a", energy=16)
    contact_specs.param_new(type_1="Medium", type_2="b", energy=16)
    contact_specs.param_new(type_1="a", type_2="a", energy=jaa)
    contact_specs.param_new(type_1="a", type_2="b", energy=jab)
    contact_specs.param_new(type_1="b", type_2="b", energy=jbb)
    specs.append(contact_specs)

    connect_specs = ConnectivityGlobalPlugin(fast=True)
    connect_specs.cell_type_append("a")
    connect_specs.cell_type_append("b")
    specs.append(connect_specs)

    unif_init_specs = UniformInitializer()
    unif_init_specs.region_new(width=5, pt_min=(0, 0, 0), pt_max=(dim_x, dim_y, 1), cell_types=["a", "b"])
    specs.append(unif_init_specs)

    cc3d_sim = CC3DSimService()
    cc3d_sim.register_specs(specs)
    cc3d_sim.run()
    cc3d_sim.init()
    cc3d_sim.start()
    for _ in trange(num_steps, desc=f'Simulation {jaa}, {jab}, {jbb}'):
        cc3d_sim.step()

    cc3d_sim.store_lattice_snapshot(
        output_dir_name=output_dir,
        output_file_core_name=f'sim {adhenergy[n][0]}_{adhenergy[n][1]}_{adhenergy[n][2]} - step'
    )
    # cc3d_sim.visualize()
    cc3d_sim.finish()


if __name__ == '__main__':
    for n in trange(len(adhenergy), desc='Batch progress'):
        main(adhenergy[n][0], adhenergy[n][1], adhenergy[n][2])

# coordinates options: dir(cc3d_sim) = sim_output?, store_lattice_function.