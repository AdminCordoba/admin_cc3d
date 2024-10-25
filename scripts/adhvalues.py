import numpy as np
import math

# Muestreo logarítmico
vals_log = [0, 10, 100, 1000, 10000, 100000, 1000000]
combs_log = []
for aa in vals_log:
    for bb in vals_log:
        for ab in vals_log:
            for am in vals_log:
                for bm in vals_log:
                    combs_log.append([aa, bb, ab, am, bm])

print(len(combs_log)) #16807
combs_log_arr = np.array(combs_log)
print(combs_log_arr)

goodm = []
for i in range(len(combs_log)):
    goodm.append(combs_log[i][0] <= combs_log[i][3] and combs_log[i][1] <= combs_log[i][4] and combs_log[i][2] <= combs_log[i][3] and combs_log[i][2] <= combs_log[i][4])
print(len(combs_log_arr[goodm])) #3164
print(len(combs_log_arr[list(~np.array(goodm))])) #13643
print(combs_log_arr[list(~np.array(goodm))])

# Muestreo uniforme
vals_unif = np.linspace(0, 1000000, 7)
for i in range(len(vals_unif)):
    vals_unif[i] = math.ceil(vals_unif[i])
print(vals_unif)

combs_unif = []
for aa in vals_unif:
    for bb in vals_unif:
        for ab in vals_unif:
            for am in vals_unif:
                for bm in vals_unif:
                    combs_unif.append([aa, bb, ab, am, bm])

print(len(combs_unif)) #16807
combs_unif_arr = np.array(combs_unif)
print(combs_unif_arr)

goodm = []
for i in range(len(combs_unif)):
    goodm.append(combs_unif[i][0] <= combs_unif[i][3] and combs_unif[i][1] <= combs_unif[i][4] and combs_unif[i][2] <= combs_unif[i][3] and combs_unif[i][2] <= combs_unif[i][4])
print(len(combs_unif_arr[goodm])) #3164
print(len(combs_unif_arr[list(~np.array(goodm))])) #13643
print(combs_unif_arr[list(~np.array(goodm))])

