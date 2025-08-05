from cc3d.core.PyCoreSpecs import Metadata, PottsCore
from cc3d.core.PyCoreSpecs import CellTypePlugin, VolumePlugin, SurfacePlugin
from cc3d.core.PyCoreSpecs import ContactPlugin, ConnectivityGlobalPlugin
from cc3d.core.PyCoreSpecs import UniformInitializer, BlobInitializer
from cc3d.core.PySteppables import *
from explicit_cycles_annealing import TempAnnealingSteppable
from cc3d.CompuCellSetup.CC3DCaller import CC3DSimService
from tqdm.auto import trange
#from adhvalues import combs

#output_dir = '/home/admincordoba/Documents/Adhesividad/Output'
num_steps = 2000

def main(jaa, jab, jbb):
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

    contact_specs = ContactPlugin(neighbor_order=2)
    contact_specs.param_new(type_1="Medium", type_2="a", energy=200)
    contact_specs.param_new(type_1="Medium", type_2="b", energy=200)
    contact_specs.param_new(type_1="a", type_2="a", energy=jaa)
    contact_specs.param_new(type_1="a", type_2="b", energy=jab)
    contact_specs.param_new(type_1="b", type_2="b", energy=jbb)
    specs.append(contact_specs)

    connect_specs = ConnectivityGlobalPlugin(fast=True)
    connect_specs.cell_type_append("a")
    connect_specs.cell_type_append("b")
    specs.append(connect_specs)

    blob_init_specs = BlobInitializer()
    blob_init_specs.region_new(gap=0, width=5, radius=45, center=(50,50,0), cell_types=["a", "b"])
    # unif_init_specs.region_new(width=10, pt_min=(0,0,0), pt_max=(dim_x, dim_y, 1), cell_types=["a", "b"])
    specs.append(blob_init_specs)

    cc3d_sim = CC3DSimService()
    cc3d_sim.register_specs(specs)
    cc3d_sim.register_steppable(steppable=TempAnnealingSteppable, frequency=1)
    cc3d_sim.run()
    cc3d_sim.init()
    cc3d_sim.start()

    # Show a single frame to visualize simulation data as it is generated.
    cc3d_sim.visualize()

    # Wait for the user to trigger execution
    input('Press any key to continue...')

    # Execute num_steps
    for _ in trange(num_steps, desc=f'Simulation {jaa}, {jab}, {jbb}'):
        cc3d_sim.step()
        print('Pottstemp (main script):' + str(specs[1].__dict__['spec_dict']['fluctuation_amplitude']))
        
    # cc3d_sim.store_lattice_snapshot(
    #     output_dir_name=output_dir,
    #     output_file_core_name=f'sim_{jaa}_{jab}_{jbb}')
    
    cc3d_sim.finish()

# if __name__ == '__main__':
#     for n in trange(len(combs), desc='Batch progress'):
#         main(combs[n][0], combs[n][1], combs[n][2])

if __name__ == '__main__':
    main(10, 100, 10)

# Métodos que explore para imprimir la temperatura
# print(specs[1].__getattribute__)
# print(specs[1].__getstate__)
# print(specs[1].check_dict)
# print(specs[1].check_inputs)
# print(specs[1].core)
# print(specs[1].core_accesor_name)
# print(specs[1].energy_function_calculator_stat)
# print(specs[1].fluctuation_amplitude_const)
# print(specs[1].fluctution_amplitude_function)
# print(specs[1].fluctuation_amplitude_type)
# print(specs[1].get_pottse)
# print(specs[1].spec_dict)
# print(specs[1].steps)
# self.specs.registry.core_specs["potts"].fluctuation_amplitude_const(pottstemp)

# ['__abstractmethods__', '__annotations__', '__class__', '__delattr__', '__dict__', '__dir__', '__doc__', 
# '__eq__', '__format__', '__ge__', '__getattribute__', '__getstate__', '__gt__', '__hash__', '__init__', 
# '__init_subclass__', '__le__', '__lt__', '__module__', '__ne__', '__new__', '__reduce__', '__reduce_ex__', 
# '__repr__', '__setattr__', '__setstate__', '__sizeof__', '__slots__', '__str__', '__subclasshook__', 
# '__weakref__', '_abc_impl', '_el', 'anneal', 'boundary_x', 'boundary_y', 'boundary_z', 'check_dict', 
# 'check_inputs', 'core', 'core_accessor_name', 'depends_on', 'dim_x', 'dim_y', 'dim_z', 
# 'energy_function_calculator_stat', 'find_xml_by_attr', 'fluctuation_amplitude_const', 
# 'fluctuation_amplitude_function', 'fluctuation_amplitude_type', 'from_xml', 'from_xml_str', 
# 'generate_header', 'get_potts', 'lattice_type', 'name', 'neighbor_order', 'offset', 'random_seed', 
# 'registered_name', 'spec_dict', 'steer', 'steps', 'type', 'validate', 'xml']
