import os
import pandas as pd
import random

# Setting new generation F1 pif file
cell_type_a = ["a1", "a2"]
cell_type_b = ["b1", "b2"]
weights_a = [1, 1]
weights_b = [1, 1]

a_cells_f1 = random.choices(cell_type_a, weights = weights_a, k = 32)
b_cells_f1 = random.choices(cell_type_b, weights = weights_b, k = 32)

f1 = [a_cells_f1[0:2], b_cells_f1[0:2], a_cells_f1[2:4], b_cells_f1[2:4],
      b_cells_f1[4:6], a_cells_f1[4:6], b_cells_f1[6:8], a_cells_f1[6:8],
      a_cells_f1[8:10], b_cells_f1[8:10], a_cells_f1[10:12], b_cells_f1[10:12],
      b_cells_f1[12:14], a_cells_f1[12:14], b_cells_f1[14:16], a_cells_f1[14:16],
      a_cells_f1[16:18], b_cells_f1[16:18], a_cells_f1[18:20], b_cells_f1[18:20],
      b_cells_f1[20:22], a_cells_f1[20:22], b_cells_f1[22:24], a_cells_f1[22:24],
      a_cells_f1[24:26], b_cells_f1[24:26], a_cells_f1[26:28], b_cells_f1[26:28],
      b_cells_f1[28:30], a_cells_f1[28:30], b_cells_f1[30:32], a_cells_f1[30:32]]

f1 = [item for sublist in f1 for item in sublist]
print(f1)

os.chdir('/home/adminc/Documents/admin_cc3d/scripts')
checkeboard_csv = pd.read_csv('checkerboard_2alleles.csv', header = None)
checkeboard_csv.iloc[:, 1] = f1
checkeboard_csv.to_csv('checkerboard_2alleles_f1.csv')
# Next, I had to manually remove the first column, ie in google sheets, and then convert csv to pif, i.e. replace all commas with spaces and rename file