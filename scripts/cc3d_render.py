from os import listdir
from os.path import join, isfile
from cc3d.CompuCellSetup.CC3DRenderer import CC3DRenderer, standard_lds_file, standard_screenshot_file

sim_dir = '/home/admincordoba/Documents/Adhesividad/scripts/homo_morphospace_multiSim.py'
output_dir = '/home/admincordoba/Documents/Adhesividad/Output/muestra_3x3_160925'
render_dir_abs = '/home/admincordoba/Documents/Adhesividad/Figures/muestra_3x3_160925'
onlyfiles = [f for f in listdir(output_dir) if isfile(join(output_dir, f))]
# print(onlyfiles)

def main():
    lds_file = standard_lds_file(output_dir)  # lattice data summary file
    screenshot_spec = standard_screenshot_file(sim_dir)  # screenshot json
    # Render results and store the renders in a specific location
    cc3d_renderer = CC3DRenderer(
        lds_file=lds_file,
        screenshot_spec=screenshot_spec,
        output_dir=render_dir_abs
    )
    CC3DRenderer()
    cc3d_renderer.initialize()  # Initialize CC3D rendering backend; we can do manipulations before and after this call
    cc3d_renderer.export_all()  # Render and export all available results

if __name__ == '__main__':
        for n in range(len(onlyfiles)):
             main()
