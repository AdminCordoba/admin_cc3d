import numpy as np
import math

# Muestreo logarítmico
vals_log = [0, 10, 100, 1000, 10000, 100000, 1000000]
combs_log = []
for jam in vals_log:
    for jbm in vals_log:
        for jaa in vals_log:
            for jab in vals_log:
                for jbb in vals_log:
                    combs_log.append([jam, jbm ,jaa, jab, jbb])

print(len(combs_log)) #16807
combs_log_arr = np.array(combs_log)
print(combs_log_arr)

goodm = []
for i in range(len(combs_log)):
    goodm.append(combs_log[i][2] <= combs_log[i][0] and combs_log[i][4] <= combs_log[i][1] and combs_log[i][3] <= combs_log[i][0] and combs_log[i][3] <= combs_log[i][1])
print(len(combs_log_arr[goodm])) #3164
print(len(combs_log_arr[list(~np.array(goodm))])) #13643
print(combs_log_arr[list(~np.array(goodm))])

# Muestreo uniforme
vals_unif = np.linspace(0, 1000000, 7)
for i in range(len(vals_unif)):
    vals_unif[i] = math.ceil(vals_unif[i])
print(vals_unif)

combs_unif = []
for jam in vals_unif:
    for jbm in vals_unif:
        for jaa in vals_unif:
            for jab in vals_unif:
                for jbb in vals_unif:
                    combs_unif.append([jam, jbm ,jaa, jab, jbb])

print(len(combs_unif)) #16807
combs_unif_arr = np.array(combs_unif)
print(combs_unif_arr)

goodm = []
for i in range(len(combs_unif)):
    goodm.append(combs_log[i][2] <= combs_log[i][0] and combs_log[i][4] <= combs_log[i][1] and combs_log[i][3] <= combs_log[i][0] and combs_log[i][3] <= combs_log[i][1])
print(len(combs_unif_arr[goodm])) #3164
print(len(combs_unif_arr[list(~np.array(goodm))])) #13643
print(combs_unif_arr[list(~np.array(goodm))])

