##################################################
# Adhesion values for single allele per celltype #
##################################################
import numpy as np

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
