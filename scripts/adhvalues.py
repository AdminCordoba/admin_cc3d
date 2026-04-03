##################################################
# Adhesion values for single allele per celltype #
##################################################
from tqdm.auto import trange
import numpy as np
import pandas as pd
import os

# 11*11*11
vals = np.linspace(1, 100, 5)
vals = [int(n) for n in vals]
print(vals)

combs = []
for jaa in vals:
    for jab in vals:
        for jbb in vals:
            combs.append([jaa, jab, jbb])

print(len(combs)) #1331
combs = np.array(combs)

random_indices = np.random.choice(combs.shape[0], size=9, replace=False)
random_combs = combs[random_indices]
print(random_combs)

# combs_df = pd.DataFrame(combs)
# os.chdir('/home/adminc/Documents/admin_cc3d/Output')
# combs_df.to_csv('homo_adh_df.csv', index=False)
