##################################################
# Adhesion values for single allele per celltype #
##################################################
from tqdm.auto import trange
import numpy as np
import pandas as pd

vals = np.linspace(1, 100, 5)
vals = [int(n) for n in vals]
print(vals)

combs = []
for jaa in vals:
    for jab in vals:
        for jbb in vals:
            combs.append([jaa, jab, jbb])

print(len(combs))
# combs = np.array(combs)
# combs_df = pd.DataFrame(combs)
print(combs)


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

# combs_df.to_csv('homo_adh_df.csv', index=False)
