##################################################
# Adhesion values for single allele per celltype #
##################################################
from tqdm.auto import trange
import numpy as np
import pandas as pd
import os

# 11*11*11
# vals = np.linspace(1, 100, 5)
# vals = [int(n) for n in vals]
# print(vals)

# combs = []
# for jaa in vals:
#     for jab in vals:
#         for jbb in vals:
#             combs.append([jaa, jab, jbb])

# print(len(combs)) #1331
# combs = np.array(combs)

# random_indices = np.random.choice(combs.shape[0], size=9, replace=False)
# random_combs = combs[random_indices]
random_combs = [[25, 1, 100], 
                [75, 1, 75], 
                [25, 75, 100], 
                [1, 50, 50], 
                [1, 50, 100],
                [50, 75, 1], 
                [1, 1, 100], 
                [50, 25, 1], 
                [25, 25, 100], 
                [50, 50, 50]]
# print(random_combs)

# heritability_combs = [[1, 1, 1],
#               [100, 1, 1],
#               [1, 100, 1],
#               [100, 100, 1],
#               [1, 1, 100],
#               [100, 1, 100],
#               [1, 100, 100],
#               [100, 100, 100],
#               [17, 17, 17],
#               [83, 17, 17],
#               [17, 83, 17],
#               [83, 83, 17],
#               [17, 17, 83],
#               [83, 17, 83],
#               [17, 83, 83],
#               [83, 83, 83],
#               [34, 34, 34],
#               [67, 34, 34],
#               [34, 67, 34],
#               [67, 67, 34], 
#               [34, 34, 67],
#               [67, 34, 67],
#               [34, 67, 67],
#               [67, 67, 67],
#               [50, 50, 50]]

# combs_df = pd.DataFrame(combs)
# os.chdir('/home/adminc/Documents/admin_cc3d/Output')
# combs_df.to_csv('homo_adh_df.csv', index=False)
