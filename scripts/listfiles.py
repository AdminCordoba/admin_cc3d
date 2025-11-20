from os import listdir, chdir
from os.path import isfile, join
import pandas as pd

chdir('/home/adminc/Documents/admin_cc3d/Output')

#################################################################################################
# path02 = '/home/adminc/Documents/admin_cc3d/Output/hetero_11x11_021025/hetero_11x11_021025'
# files_hetero02_ls = [f for f in listdir(path02) if isfile(join(path02, f))]
# files_hetero02_df = pd.DataFrame(files_hetero02_ls, columns=['Filenames'])
# files_hetero02_df.to_csv('files_hetero02.csv', index=False)

# path03 = '/home/adminc/Documents/admin_cc3d/Output/hetero_11x11_031025/hetero_11x11_031025'
# files_hetero03_ls = [f for f in listdir(path03) if isfile(join(path03, f))]
# files_hetero03_df = pd.DataFrame(files_hetero03_ls, columns=['Filenames'])
# files_hetero03_df.to_csv('files_hetero03.csv', index=False)

# path04 = '/home/adminc/Documents/admin_cc3d/Output/hetero_11x11_041025/hetero_11x11_041025'
# files_hetero04_ls = [f for f in listdir(path04) if isfile(join(path04, f))]
# files_hetero04_df = pd.DataFrame(files_hetero04_ls, columns=['Filenames'])
# files_hetero04_df.to_csv('files_hetero04.csv', index=False)

# path = '/home/adminc/Documents/admin_cc3d/Output/homo_11x11_240925/homo_11x11_240925'
# files_homo_ls = [f for f in listdir(path) if isfile(join(path, f))]
# files_homo_df = pd.DataFrame(files_homo_ls, columns=['Filenames'])
# files_homo_df.to_csv('files_homo.csv', index=False)

##################################################################################################
adh_pathhomo = '/home/adminc/Documents/admin_cc3d/Output/homo_adh_df.csv'
adh_path02 = '/home/adminc/Documents/admin_cc3d/Output/hetero_adh_df_021025.csv'
adh_path03 = '/home/adminc/Documents/admin_cc3d/Output/hetero_adh_df_031025.csv'
adh_path04 = '/home/adminc/Documents/admin_cc3d/Output/hetero_adh_df_041025.csv'
homo_adh = pd.read_csv(adh_pathhomo)
hetero_adh02 = pd.read_csv(adh_path02)
hetero_adh03 = pd.read_csv(adh_path03)
hetero_adh04 = pd.read_csv(adh_path04)

files_pathhomo = '/home/adminc/Documents/admin_cc3d/Output/files_homo.csv'
files_path02 = '/home/adminc/Documents/admin_cc3d/Output/files_hetero02.csv'
files_path03 = '/home/adminc/Documents/admin_cc3d/Output/files_hetero03.csv'
files_path04 = '/home/adminc/Documents/admin_cc3d/Output/files_hetero04.csv'
files_homo = pd.read_csv(files_pathhomo)
files_adh02 = pd.read_csv(files_path02)
files_adh03 = pd.read_csv(files_path03)
files_adh04 = pd.read_csv(files_path04)

stats_path02 = '/home/adminc/Documents/admin_cc3d/Output/stats_check_df_021025.csv'
stats_path03 = '/home/adminc/Documents/admin_cc3d/Output/stats_check_df_031025.csv'
stats_path04 = '/home/adminc/Documents/admin_cc3d/Output/stats_check_df_041025.csv'
stats02 = pd.read_csv(stats_path02)
stats03 = pd.read_csv(stats_path03)
stats04 = pd.read_csv(stats_path04)

# Homo_morpho
homo_adh['fname'] = homo_adh[['aa', 'ab', 'bb']].astype(str).agg('_'.join, axis=1)
adh_fnamehomo = homo_adh['fname']
order_mappinghomo = {value: idx for idx, value in enumerate(adh_fnamehomo)}

files_homo['extracted'] = files_homo['Filenames'].str.replace('sim_', '', regex=False).str.replace('_30500.vtk', '',regex=False)
files_homo['sort_key'] = files_homo['extracted'].map(order_mappinghomo)
files_homo_sorted = files_homo.sort_values('sort_key')
files_homo_sorted = files_homo_sorted[['Filenames']].reset_index(drop=True)

mask = homo_adh['ab'] == 1
indices_homo_sec1 = homo_adh[mask].index
homo_sec1 = files_homo_sorted.loc[indices_homo_sec1]

# Hetero02
hetero_adh02['fname'] = hetero_adh02[['a1a1','a1a2','a2a2','a1b1','a1b2','a2b1','a2b2','b1b1','b1b2','b2b2']].astype(str).agg('_'.join, axis=1)
adh_fname02 = hetero_adh02['fname']
order_mapping02 = {value: idx for idx, value in enumerate(adh_fname02)}

files_adh02['extracted'] = files_adh02['Filenames'].str.replace('sim_', '', regex=False).str.replace('_30500.vtk', '',regex=False)
files_adh02['sort_key'] = files_adh02['extracted'].map(order_mapping02)
files_adh02_sorted = files_adh02.sort_values('sort_key')
files_adh02_sorted = files_adh02_sorted[['Filenames']].reset_index(drop=True)

mask = stats02['ab_provided_mean'] == 1
indices_hetero02_sec1 = 



hetero_adh03['fname'] = hetero_adh03[['a1a1','a1a2','a2a2','a1b1','a1b2','a2b1','a2b2','b1b1','b1b2','b2b2']].astype(str).agg('_'.join, axis=1)
adh_fname03 = hetero_adh03['fname']
order_mapping03 = {value: idx for idx, value in enumerate(adh_fname03)}

files_adh03['extracted'] = files_adh03['Filenames'].str.replace('sim_', '', regex=False).str.replace('_30500.vtk', '',regex=False)
files_adh03['sort_key'] = files_adh03['extracted'].map(order_mapping03)
files_adh03_sorted = files_adh03.sort_values('sort_key')
files_adh03_sorted = files_adh03_sorted[['Filenames']].reset_index(drop=True)


hetero_adh04['fname'] = hetero_adh04[['a1a1','a1a2','a2a2','a1b1','a1b2','a2b1','a2b2','b1b1','b1b2','b2b2']].astype(str).agg('_'.join, axis=1)
adh_fname04 = hetero_adh04['fname']
order_mapping04 = {value: idx for idx, value in enumerate(adh_fname04)}

files_adh04['extracted'] = files_adh04['Filenames'].str.replace('sim_', '', regex=False).str.replace('_30500.vtk', '',regex=False)
files_adh04['sort_key'] = files_adh04['extracted'].map(order_mapping04)
files_adh04_sorted = files_adh04.sort_values('sort_key')
files_adh04_sorted = files_adh04_sorted[['Filenames']].reset_index(drop=True)

'''