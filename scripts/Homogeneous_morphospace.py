from cc3d.cpp import CompuCell
from cc3d.core.PyCoreSpecs import Metadata, PottsCore
from cc3d.core.PyCoreSpecs import CellTypePlugin, VolumePlugin, SurfacePlugin
from cc3d.core.PyCoreSpecs import ContactPlugin, ConnectivityGlobalPlugin
from cc3d.core.PyCoreSpecs import CenterOfMassPlugin, NeighborTrackerPlugin
from cc3d.core.PyCoreSpecs import BlobInitializer
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService
from tqdm.auto import trange
from adhvalues import sample
#from annealing import TempAnnealingSteppable

output_dir = '/home/admincordoba/Documents/Adhesividad/Output/muestra_21x21'

CompuCell.CC3DLogger.get().disableConsoleLogging()

num_steps = 10000

def main(jam, jbm ,jaa, jab, jbb):
    dim_x = dim_y = 100
    #pottstemp = 10
    specs = [
        Metadata(num_processors=8),
        PottsCore(dim_x=dim_x,
                  dim_y=dim_y,
                  neighbor_order=1,
                  boundary_x="NoFlux",
                  boundary_y="NoFlux",
                  fluctuation_amplitude=10)
    ]
    
    cell_types = ["a", "b"]
    specs.append(CellTypePlugin(*cell_types))

    volume_specs = VolumePlugin()
    for ct in cell_types:
        volume_specs.param_new(ct, target_volume=50, lambda_volume=5)
    specs.append(volume_specs)

    surface_specs = SurfacePlugin()
    for ct in cell_types:
        surface_specs.param_new(ct, target_surface=20, lambda_surface=5)
    specs.append(surface_specs)

    centroid_specs = CenterOfMassPlugin()
    specs.append(centroid_specs)

    neighbortracker_specs = NeighborTrackerPlugin()
    specs.append(neighbortracker_specs)

    contact_specs = ContactPlugin(neighbor_order=2)
    contact_specs.param_new(type_1="Medium", type_2="a", energy=jam)
    contact_specs.param_new(type_1="Medium", type_2="b", energy=jbm)
    contact_specs.param_new(type_1="a", type_2="a", energy=jaa)
    contact_specs.param_new(type_1="a", type_2="b", energy=jab)
    contact_specs.param_new(type_1="b", type_2="b", energy=jbb)
    specs.append(contact_specs)

    connect_specs = ConnectivityGlobalPlugin(fast=True)
    connect_specs.cell_type_append("a")
    connect_specs.cell_type_append("b")
    specs.append(connect_specs)

    blob_init_specs = BlobInitializer()
    blob_init_specs.region_new(width=5, radius=40, center=(50, 50, 0), gap=0, cell_types=cell_types)
    specs.append(blob_init_specs)

    cc3d_sim = CC3DSimService()
    cc3d_sim.register_specs(specs)
    #cc3d_sim.register_steppable(steppable=TempAnnealingSteppable, frequency=1)
    cc3d_sim.run()
    cc3d_sim.init()
    cc3d_sim.start()
    for _ in trange(num_steps, desc=f'Simulation {jam}, {jbm}, {jaa}, {jab}, {jbb}'):
        cc3d_sim.step()

    cc3d_sim.store_lattice_snapshot(
        output_dir_name=output_dir,
        output_file_core_name=f'sim_{jaa}_{jab}_{jbb}')
    
    cc3d_sim.finish()


if __name__ == '__main__':
    for n in trange(len(sample), desc='Batch progress'):
        main(200, 200, sample[n][0], sample[n][1], sample[n][2])

# coordinates options: dir(cc3d_sim) = sim_output?, store_lattice_function.