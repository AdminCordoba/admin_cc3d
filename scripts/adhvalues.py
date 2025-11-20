##################################################
# Adhesion values for single allele per celltype #
##################################################
import numpy as np
import pandas as pd
import os

# 11*11*11
vals = np.linspace(1, 100, 11)
vals = [int(n) for n in vals]
# print(vals)

combs = []
for jaa in vals:
    for jab in vals:
        for jbb in vals:
            combs.append([jaa, jab, jbb])

# print(len(combs)) #1331
combs = np.array(combs)
# print(combs)

# combs_df = pd.DataFrame(combs)
# os.chdir('/home/adminc/Documents/admin_cc3d/Output')
# combs_df.to_csv('homo_adh_df.csv', index=False)

# random_indices = np.random.choice(1331, size=5, replace=False)
# random_rows = combs[random_indices]
# print(random_rows)
