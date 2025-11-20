import os
import pandas as pd

os.chdir('/home/adminc/Documents/admin_cc3d/Output')
stats_hetero_02 = pd.read_csv('stats_check_df_021025.csv')
stats_hetero_03 = pd.read_csv('stats_check_df_031025.csv')
stats_hetero_04 = pd.read_csv('stats_check_df_041025.csv')
hetero_adh_02 = pd.read_csv('hetero_adh_df_021025.csv')
hetero_adh_03 = pd.read_csv('hetero_adh_df_031025.csv')
hetero_adh_04 = pd.read_csv('hetero_adh_df_041025.csv')

# print(stats_hetero_02.head)
ind = stats_hetero_03.index[(stats_hetero_03['aa_provided_mean'] == 20) & (stats_hetero_03['ab_provided_mean'] == 90) & (stats_hetero_03['bb_provided_mean'] == 50)]
print(ind)
print(stats_hetero_03.iloc[ind, :])
print(hetero_adh_03.iloc[ind, :])