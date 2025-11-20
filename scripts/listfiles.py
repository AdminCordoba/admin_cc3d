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
files_homo_sorted.to_csv('files_homo.csv', index=False)

mask = homo_adh['ab'] == 1
indices_homo_sec1 = homo_adh[mask].index
homo_sec1 = files_homo_sorted.loc[indices_homo_sec1]
homo_sec1.to_csv('homo_sec1.csv', index=False)

mask = homo_adh['ab'] == 10
indices_homo_sec10 = homo_adh[mask].index
homo_sec10 = files_homo_sorted.loc[indices_homo_sec10]
homo_sec10.to_csv('homo_sec10.csv', index=False)

mask = homo_adh['ab'] == 20
indices_homo_sec20 = homo_adh[mask].index
homo_sec20 = files_homo_sorted.loc[indices_homo_sec20]
homo_sec20.to_csv('homo_sec20.csv', index=False)

mask = homo_adh['ab'] == 30
indices_homo_sec30 = homo_adh[mask].index
homo_sec30 = files_homo_sorted.loc[indices_homo_sec30]
homo_sec30.to_csv('homo_sec30.csv', index=False)

mask = homo_adh['ab'] == 40
indices_homo_sec40 = homo_adh[mask].index
homo_sec40 = files_homo_sorted.loc[indices_homo_sec40]
homo_sec40.to_csv('homo_sec40.csv', index=False)

mask = homo_adh['ab'] == 50
indices_homo_sec50 = homo_adh[mask].index
homo_sec50 = files_homo_sorted.loc[indices_homo_sec50]
homo_sec50.to_csv('homo_sec50.csv', index=False)

mask = homo_adh['ab'] == 60
indices_homo_sec60 = homo_adh[mask].index
homo_sec60 = files_homo_sorted.loc[indices_homo_sec60]
homo_sec60.to_csv('homo_sec60.csv', index=False)

mask = homo_adh['ab'] == 70
indices_homo_sec70 = homo_adh[mask].index
homo_sec70 = files_homo_sorted.loc[indices_homo_sec70]
homo_sec70.to_csv('homo_sec70.csv', index=False)

mask = homo_adh['ab'] == 80
indices_homo_sec80 = homo_adh[mask].index
homo_sec80 = files_homo_sorted.loc[indices_homo_sec80]
homo_sec80.to_csv('homo_sec80.csv', index=False)

mask = homo_adh['ab'] == 90
indices_homo_sec90 = homo_adh[mask].index
homo_sec90 = files_homo_sorted.loc[indices_homo_sec90]
homo_sec90.to_csv('homo_sec90.csv', index=False)

mask = homo_adh['ab'] == 100
indices_homo_sec100 = homo_adh[mask].index
homo_sec100 = files_homo_sorted.loc[indices_homo_sec100]
homo_sec100.to_csv('homo_sec100.csv', index=False)

# Hetero02
hetero_adh02['fname'] = hetero_adh02[['a1a1','a1a2','a2a2','a1b1','a1b2','a2b1','a2b2','b1b1','b1b2','b2b2']].astype(str).agg('_'.join, axis=1)
adh_fname02 = hetero_adh02['fname']
order_mapping02 = {value: idx for idx, value in enumerate(adh_fname02)}

files_adh02['extracted'] = files_adh02['Filenames'].str.replace('sim_', '', regex=False).str.replace('_30500.vtk', '',regex=False)
files_adh02['sort_key'] = files_adh02['extracted'].map(order_mapping02)
files_adh02_sorted = files_adh02.sort_values('sort_key')
files_adh02_sorted = files_adh02_sorted[['Filenames']].reset_index(drop=True)
files_adh02_sorted.to_csv('files_hetero02.csv', index=False)

mask = stats02['ab_provided_mean'] == 1
indices_hetero02_sec1 = stats02[mask].index
hetero02_sec1 = files_adh02_sorted.loc[indices_hetero02_sec1]
hetero02_sec1.to_csv('hetero02_sec1.csv', index=False)

mask = stats02['ab_provided_mean'] == 10
indices_hetero02_sec10 = stats02[mask].index
hetero02_sec10 = files_adh02_sorted.loc[indices_hetero02_sec10]
hetero02_sec10.to_csv('hetero02_sec10.csv', index=False)

mask = stats02['ab_provided_mean'] == 20
indices_hetero02_sec20 = stats02[mask].index
hetero02_sec20 = files_adh02_sorted.loc[indices_hetero02_sec20]
hetero02_sec20.to_csv('hetero02_sec20.csv', index=False)

mask = stats02['ab_provided_mean'] == 30
indices_hetero02_sec30 = stats02[mask].index
hetero02_sec30 = files_adh02_sorted.loc[indices_hetero02_sec30]
hetero02_sec30.to_csv('hetero02_sec30.csv', index=False)

mask = stats02['ab_provided_mean'] == 40
indices_hetero02_sec40 = stats02[mask].index
hetero02_sec40 = files_adh02_sorted.loc[indices_hetero02_sec40]
hetero02_sec40.to_csv('hetero02_sec40.csv', index=False)

mask = stats02['ab_provided_mean'] == 50
indices_hetero02_sec50 = stats02[mask].index
hetero02_sec50 = files_adh02_sorted.loc[indices_hetero02_sec50]
hetero02_sec50.to_csv('hetero02_sec50.csv', index=False)

mask = stats02['ab_provided_mean'] == 60
indices_hetero02_sec60 = stats02[mask].index
hetero02_sec60 = files_adh02_sorted.loc[indices_hetero02_sec60]
hetero02_sec60.to_csv('hetero02_sec60.csv', index=False)

mask = stats02['ab_provided_mean'] == 70
indices_hetero02_sec70 = stats02[mask].index
hetero02_sec70 = files_adh02_sorted.loc[indices_hetero02_sec70]
hetero02_sec70.to_csv('hetero02_sec70.csv', index=False)

mask = stats02['ab_provided_mean'] == 80
indices_hetero02_sec80 = stats02[mask].index
hetero02_sec80 = files_adh02_sorted.loc[indices_hetero02_sec80]
hetero02_sec80.to_csv('hetero02_sec80.csv', index=False)

mask = stats02['ab_provided_mean'] == 90
indices_hetero02_sec90 = stats02[mask].index
hetero02_sec90 = files_adh02_sorted.loc[indices_hetero02_sec90]
hetero02_sec90.to_csv('hetero02_sec90.csv', index=False)

mask = stats02['ab_provided_mean'] == 100
indices_hetero02_sec100 = stats02[mask].index
hetero02_sec100 = files_adh02_sorted.loc[indices_hetero02_sec100]
hetero02_sec100.to_csv('hetero02_sec100.csv', index=False)

# Hetero03
hetero_adh03['fname'] = hetero_adh03[['a1a1','a1a2','a2a2','a1b1','a1b2','a2b1','a2b2','b1b1','b1b2','b2b2']].astype(str).agg('_'.join, axis=1)
adh_fname03 = hetero_adh03['fname']
order_mapping03 = {value: idx for idx, value in enumerate(adh_fname03)}

files_adh03['extracted'] = files_adh03['Filenames'].str.replace('sim_', '', regex=False).str.replace('_30500.vtk', '',regex=False)
files_adh03['sort_key'] = files_adh03['extracted'].map(order_mapping03)
files_adh03_sorted = files_adh03.sort_values('sort_key')
files_adh03_sorted = files_adh03_sorted[['Filenames']].reset_index(drop=True)
files_adh03_sorted.to_csv('files_hetero03.csv', index=False)

mask = stats03['ab_provided_mean'] == 1
indices_hetero03_sec1 = stats03[mask].index
hetero03_sec1 = files_adh03_sorted.loc[indices_hetero03_sec1]
hetero03_sec1.to_csv('hetero03_sec1.csv', index=False)

mask = stats03['ab_provided_mean'] == 10
indices_hetero03_sec10 = stats03[mask].index
hetero03_sec10 = files_adh03_sorted.loc[indices_hetero03_sec10]
hetero03_sec10.to_csv('hetero03_sec10.csv', index=False)

mask = stats03['ab_provided_mean'] == 20
indices_hetero03_sec20 = stats03[mask].index
hetero03_sec20 = files_adh03_sorted.loc[indices_hetero03_sec20]
hetero03_sec20.to_csv('hetero03_sec20.csv', index=False)

mask = stats03['ab_provided_mean'] == 30
indices_hetero03_sec30 = stats03[mask].index
hetero03_sec30 = files_adh03_sorted.loc[indices_hetero03_sec30]
hetero03_sec30.to_csv('hetero03_sec30.csv', index=False)

mask = stats03['ab_provided_mean'] == 40
indices_hetero03_sec40 = stats03[mask].index
hetero03_sec40 = files_adh03_sorted.loc[indices_hetero03_sec40]
hetero03_sec40.to_csv('hetero03_sec40.csv', index=False)

mask = stats03['ab_provided_mean'] == 50
indices_hetero03_sec50 = stats03[mask].index
hetero03_sec50 = files_adh03_sorted.loc[indices_hetero03_sec50]
hetero03_sec50.to_csv('hetero03_sec50.csv', index=False)

mask = stats03['ab_provided_mean'] == 60
indices_hetero03_sec60 = stats03[mask].index
hetero03_sec60 = files_adh03_sorted.loc[indices_hetero03_sec60]
hetero03_sec60.to_csv('hetero03_sec60.csv', index=False)

mask = stats03['ab_provided_mean'] == 70
indices_hetero03_sec70 = stats03[mask].index
hetero03_sec70 = files_adh03_sorted.loc[indices_hetero03_sec70]
hetero03_sec70.to_csv('hetero03_sec70.csv', index=False)

mask = stats03['ab_provided_mean'] == 80
indices_hetero03_sec80 = stats03[mask].index
hetero03_sec80 = files_adh03_sorted.loc[indices_hetero03_sec80]
hetero03_sec80.to_csv('hetero03_sec80.csv', index=False)

mask = stats03['ab_provided_mean'] == 90
indices_hetero03_sec90 = stats03[mask].index
hetero03_sec90 = files_adh03_sorted.loc[indices_hetero03_sec90]
hetero03_sec90.to_csv('hetero03_sec90.csv', index=False)

mask = stats03['ab_provided_mean'] == 100
indices_hetero03_sec100 = stats03[mask].index
hetero03_sec100 = files_adh03_sorted.loc[indices_hetero03_sec100]
hetero03_sec100.to_csv('hetero03_sec100.csv', index=False)

# Hetero04
hetero_adh04['fname'] = hetero_adh04[['a1a1','a1a2','a2a2','a1b1','a1b2','a2b1','a2b2','b1b1','b1b2','b2b2']].astype(str).agg('_'.join, axis=1)
adh_fname04 = hetero_adh04['fname']
order_mapping04 = {value: idx for idx, value in enumerate(adh_fname04)}

files_adh04['extracted'] = files_adh04['Filenames'].str.replace('sim_', '', regex=False).str.replace('_30500.vtk', '',regex=False)
files_adh04['sort_key'] = files_adh04['extracted'].map(order_mapping04)
files_adh04_sorted = files_adh04.sort_values('sort_key')
files_adh04_sorted = files_adh04_sorted[['Filenames']].reset_index(drop=True)
files_adh04_sorted.to_csv('files_hetero04.csv', index=False)

mask = stats04['ab_provided_mean'] == 1
indices_hetero04_sec1 = stats04[mask].index
hetero04_sec1 = files_adh04_sorted.loc[indices_hetero04_sec1]
hetero04_sec1.to_csv('hetero04_sec1.csv', index=False)

mask = stats04['ab_provided_mean'] == 10
indices_hetero04_sec10 = stats04[mask].index
hetero04_sec10 = files_adh04_sorted.loc[indices_hetero04_sec10]
hetero04_sec10.to_csv('hetero04_sec10.csv', index=False)

mask = stats04['ab_provided_mean'] == 20
indices_hetero04_sec20 = stats04[mask].index
hetero04_sec20 = files_adh04_sorted.loc[indices_hetero04_sec20]
hetero04_sec20.to_csv('hetero04_sec20.csv', index=False)

mask = stats04['ab_provided_mean'] == 30
indices_hetero04_sec30 = stats04[mask].index
hetero04_sec30 = files_adh04_sorted.loc[indices_hetero04_sec30]
hetero04_sec30.to_csv('hetero04_sec30.csv', index=False)

mask = stats04['ab_provided_mean'] == 40
indices_hetero04_sec40 = stats04[mask].index
hetero04_sec40 = files_adh04_sorted.loc[indices_hetero04_sec40]
hetero04_sec40.to_csv('hetero04_sec40.csv', index=False)

mask = stats04['ab_provided_mean'] == 50
indices_hetero04_sec50 = stats04[mask].index
hetero04_sec50 = files_adh04_sorted.loc[indices_hetero04_sec50]
hetero04_sec50.to_csv('hetero04_sec50.csv', index=False)

mask = stats04['ab_provided_mean'] == 60
indices_hetero04_sec60 = stats04[mask].index
hetero04_sec60 = files_adh04_sorted.loc[indices_hetero04_sec60]
hetero04_sec60.to_csv('hetero04_sec60.csv', index=False)

mask = stats04['ab_provided_mean'] == 70
indices_hetero04_sec70 = stats04[mask].index
hetero04_sec70 = files_adh04_sorted.loc[indices_hetero04_sec70]
hetero04_sec70.to_csv('hetero04_sec70.csv', index=False)

mask = stats04['ab_provided_mean'] == 80
indices_hetero04_sec80 = stats04[mask].index
hetero04_sec80 = files_adh04_sorted.loc[indices_hetero04_sec80]
hetero04_sec80.to_csv('hetero04_sec80.csv', index=False)

mask = stats04['ab_provided_mean'] == 90
indices_hetero04_sec90 = stats04[mask].index
hetero04_sec90 = files_adh04_sorted.loc[indices_hetero04_sec90]
hetero04_sec90.to_csv('hetero04_sec90.csv', index=False)

mask = stats04['ab_provided_mean'] == 100
indices_hetero04_sec100 = stats04[mask].index
hetero04_sec100 = files_adh04_sorted.loc[indices_hetero04_sec100]
hetero04_sec100.to_csv('hetero04_sec100.csv', index=False)
