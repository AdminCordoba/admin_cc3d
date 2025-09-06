##################################################
# Adhesion values for single allele per celltype #
##################################################
import numpy as np

# 11*11*11
vals = np.linspace(0, 100, 2)
vals = [int(n) for n in vals]
print(vals)

combs = []
for jaa in vals:
    for jab in vals:
        for jbb in vals:
            combs.append([jaa, jab, jbb])

print(len(combs[0:3])) #1331
combs = np.array(combs)
print(combs[0:3])
