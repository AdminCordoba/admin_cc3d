
import pandas as pd
import os

######################################
# Check simulations with fewer cells #
######################################
os.chdir('/home/admincordoba/Documents/Adhesividad/scripts')

hetero_021025 = pd.read_csv('hetero_finish_cells_021025.csv')
print(hetero_021025['Num_finishing_cells'].min())
hetero_021025_under60 = hetero_021025[hetero_021025['Num_finishing_cells'] < 60]
print(hetero_021025_under60)

hetero_031025 = pd.read_csv('hetero_finish_cells_031025.csv')
print(hetero_031025['Num_finishing_cells'].min())
hetero_031025_under60 = hetero_031025[hetero_031025['Num_finishing_cells'] < 60]
print(hetero_031025_under60)

hetero_041025 = pd.read_csv('hetero_finish_cells_041025.csv')
print(hetero_041025['Num_finishing_cells'].min())
hetero_041025_under60 = hetero_041025[hetero_041025['Num_finishing_cells'] < 60]
print(hetero_041025_under60)