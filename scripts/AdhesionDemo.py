from cc3d.core.PyCoreSpecs import Metadata, PottsCore
from cc3d.core.PyCoreSpecs import CellTypePlugin, VolumePlugin, ContactPlugin
from cc3d.core.PyCoreSpecs import UniformInitializer
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService
from cc3d.core.simservice import service_cc3d
import numpy as np

adhenergy = []
for jaa in range (2):
    for jab in range (2):
        for jbb in range (2):
            adhenergy.append([jaa, jab, jbb])
print(adhenergy)

def main(jaa, jab, jbb):
    dim_x = dim_y = 100
    specs = [
        Metadata(num_processors=4),
        PottsCore(dim_x=dim_x,
                  dim_y=dim_y,
                  neighbor_order=2,
                  boundary_x="Periodic",
                  boundary_y="Periodic")
    ]

    cell_types = ["a", "b"]
    specs.append(CellTypePlugin(*cell_types))

    volume_specs = VolumePlugin()
    for ct in cell_types:
        volume_specs.param_new(ct, target_volume=25, lambda_volume=2)
    specs.append(volume_specs)

    contact_specs = ContactPlugin(neighbor_order=2)
    contact_specs.param_new(type_1="Medium", type_2="a", energy=16)
    contact_specs.param_new(type_1="Medium", type_2="b", energy=16)
    contact_specs.param_new(type_1="a", type_2="a", energy=jaa)
    contact_specs.param_new(type_1="a", type_2="b", energy=jab)
    contact_specs.param_new(type_1="b", type_2="b", energy=jbb)
    specs.append(contact_specs)

    unif_init_specs = UniformInitializer()
    unif_init_specs.region_new(width=5, pt_min=(0, 0, 0), pt_max=(dim_x, dim_y, 1), cell_types=["a", "b"])
    specs.append(unif_init_specs)
    
    print('Starting simulation')
    cc3d_sim = service_cc3d()
    print('Checkpoint 1')
    cc3d_sim.register_specs(specs)
    print('Checkpoint 2')
    cc3d_sim.run()
    print('Checkpoint 3')
    cc3d_sim.init()
    print('Checkpoint 4')
    cc3d_sim.start()
    print('Checkpoint 5')
    while cc3d_sim.current_step < 10000:
        cc3d_sim.step()
        print(cc3d_sim.current_step)
    print('Checkpoint 6')
    cc3d_sim.store_lattice_snapshot(output_dir_name='/home/admincordoba/Documents/Adhesividad/Output',
                                    output_file_core_name=f'sim {adhenergy[n][0]}_{adhenergy[n][1]}_{adhenergy[n][2]} - step')
    print('Checkpoint 7')
    #cc3d_sim.visualize()
    cc3d_sim.finish()
    print('Finished')

if __name__ == '__main__':
     for n in range(len(adhenergy)):
        print(adhenergy[n])
        main(adhenergy[n][0], adhenergy[n][1], adhenergy[n][2])


# centroid
# agregar termino para energía, si es conexo la energia es 0, si es disconexo la energia es infinita
# coordinates options: dir(cc3d_sim) = sim_output?, store_lattice_function.