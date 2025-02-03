import matplotlib.pyplot as plt
import numpy as np
from os import listdir
from os.path import dirname, join, isfile
import re
# QT_QPA_PLATFORM=xcb python3 vtk_test.py

output_dir = '/home/admincordoba/Documents/Adhesividad/Output/muestra1-2/'
figures_dir = '/home/admincordoba/Documents/Adhesividad/Figures/muestra1-2/'
onlyfiles = [f for f in listdir(output_dir) if isfile(join(output_dir, f))]

plots = {}

for file in range(len(onlyfiles)):
  filename = join(dirname(output_dir), onlyfiles[file])
  print(filename)
  with open(filename, "r") as f:
    lines = f.readlines()

    # make auxiliar variables
    flag_section = ""
    point_types = []
    point_ids = []
    nx, ny = 0, 0

    #iterate over the lines
    for line in lines:
      # if line contains numbers pass
      if re.match(r"^[\d\s]+$", line):
        # remove the line break and split the line
        line = line.strip()
        if flag_section == "CellType":
          # append the cell types
          point_types += [int(i) for i in line.split()]
        elif flag_section == "CellId":
          # append the cell ids
          point_ids += [int(i) for i in line.split()]
        pass
      # else update the flag
      else:
        flag_section = line.split(" ")[0]
        if flag_section == "DIMENSIONS":
          # get the number of cells
          nx, ny = line.split(" ")[1:3]
        pass
    pass

  ids = np.array(point_ids).reshape(int(nx), int(ny))
  # plot the cells where id == x for x in the first 5 ids
  _ids = list(set(point_ids))
  m = [ids == x for x in _ids]
  m = [mm*(i+1) for i,mm in enumerate(m)]
  plt.imshow(sum(m))
  onlyfiles[file] = onlyfiles[file].replace("sim_200_200_", "")
  onlyfiles[file] = onlyfiles[file].replace("-step_5000.vtk", "")
  plotname = onlyfiles[file]
  figname = join(dirname(figures_dir), plotname)
  figname = figname + '-ids.png'
  print(figname)
  plt.savefig(figname)
  print("***1")

  types = np.array(point_types).reshape(int(nx), int(ny))
  # plot all the cells
  fig=plt.figure()
  plt.imshow(types)
  plots.update({plotname:fig})
  figname = join(dirname(figures_dir), plotname)
  figname = figname + '-types.png'
  print(figname)
  plt.savefig(figname)
  print("***2")
  pass

print(plots)
'''
sortedfigs = sorted(plots, key=lambda x: tuple(map(float, x.split("_"))))
print(sortedfigs)
'''
