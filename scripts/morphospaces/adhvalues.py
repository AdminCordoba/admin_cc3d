##################################################
# Adhesion values for single allele per celltype #
##################################################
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

# combs_df.to_csv('homo_adh_df.csv', index=False)
