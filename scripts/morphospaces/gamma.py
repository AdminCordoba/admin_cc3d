# import math
from scipy.stats import gamma
import numpy as np
from adhvalues import combs
import pandas as pd
from hetero_names import sorted_js

#################################################################################
# Draw heterogeneity values from distribution using homogeneous values as means #
#################################################################################

'''
# Define desired mean and standard deviation
media = 50
std = 20
variance = std**2
print(f'Promedio predefinido: {media}, Desv std predefinida: {std}')

# Estimate distribution parameters from desired mean and standard deviation
# media = alpha*tetha
# std = tetha*math.sqrt(alpha)

tetha = variance/media
alpha = (media**2)/variance
print(f'Parametros calculados a partir de media y std: tetha: {tetha}, alpha: {alpha}')
print(f'Promedio esperado: {alpha*tetha}, Desv std esperada: {tetha*(math.sqrt(alpha))}')

# Run distribution and get stats
mean, var, skew, kurt = gamma.stats(alpha, loc=0, scale = tetha, moments ='mvsk')
print(f'Promedio proporcionado: {mean}, Desv std proporcionada: {math. sqrt(var)}')

# Generate multiple random values (e.g., 1000) from distribution
num_samples = 10000
random_values_array = gamma.rvs(alpha, loc=0, scale = tetha, size = num_samples)
# random_values_array = np.random.gamma(alpha, tetha, num_samples)

# Compare stats to those estimated from sampled values
sample_mean = np.mean(random_values_array)
sample_std = np.std(random_values_array)
print(f'Promedio calculado: {sample_mean}, Desv std calculada: {sample_std}')
'''

# Set standard deviation, formulas to estimate distribution parameters and lists to store values
std = 20
variance = std**2

hetero_adh = []
stats_check = []

# Get means from adhvalues script, draw values from distribution, store them and store their stats to
# compare with desired means and stds
for n in range(len(combs)):
    for o in range(10):
        sublist =[]
        stats = []

        # jaa
        media = combs[n][0]
        tetha = variance/media
        alpha = (media**2)/variance
        num_samples = 3
        random_values_array = np.round(gamma.rvs(alpha, loc=0, scale = tetha, size = num_samples), 2)

        sample_mean = np.mean(random_values_array)
        sample_std = np.std(random_values_array)
        stats.append([media, sample_mean, std, sample_std])

        random_values_array = random_values_array.tolist()
        sublist.append(random_values_array)

        #jab
        media = combs[n][1]
        tetha = variance/media
        alpha = (media**2)/variance
        num_samples = 4
        random_values_array = np.round(gamma.rvs(alpha, loc=0, scale = tetha, size = num_samples), 2)

        sample_mean = np.mean(random_values_array)
        sample_std = np.std(random_values_array)
        stats.append([media, sample_mean, std, sample_std])

        random_values_array = random_values_array.tolist()
        sublist.append(random_values_array)
        
        #jbb
        media = combs[n][2]
        tetha = variance/media
        alpha = (media**2)/variance
        num_samples = 3
        random_values_array = np.round(gamma.rvs(alpha, loc=0, scale = tetha, size = num_samples), 2)

        sample_mean = np.mean(random_values_array)
        sample_std = np.std(random_values_array)
        stats.append([media, sample_mean, std, sample_std])

        random_values_array = random_values_array.tolist()
        sublist.append(random_values_array)

        # Output to main lists
        stats_check.append(stats)
        hetero_adh.append(sublist)

# Convert lists into dataframes and output them into csv files
flattened = pd.DataFrame([row for row in hetero_adh])
aas = pd.DataFrame(flattened.iloc[:, 0].tolist(), columns = sorted_js[0:3])
abs = pd.DataFrame(flattened.iloc[:, 1].tolist(), columns = sorted_js[3:7])
bbs = pd.DataFrame(flattened.iloc[:, 2].tolist(), columns = sorted_js[7:10])
hetero_adh_df = pd.concat([aas, abs, bbs], axis = 1)
print(hetero_adh_df.head(20))
print(len(hetero_adh_df))
hetero_adh_df.to_csv('heritability_5x5x5_hetero_adh_df', index=False)

flattened_stats = pd.DataFrame([row for row in stats_check])
aas_stats = pd.DataFrame(flattened_stats.iloc[:, 0].tolist(), columns = ['aa_provided_mean', 'aa_sample_mean',
                                                                         'aa_provided_std', 'aa_sample_std'])
abs_stats = pd.DataFrame(flattened_stats.iloc[:, 1].tolist(), columns = ['ab_provided_mean', 'ab_sample_mean',
                                                                         'ab_provided_std', 'ab_sample_std'])
bbs_stats = pd.DataFrame(flattened_stats.iloc[:, 2].tolist(), columns = ['bb_provided_mean', 'bb_sample_mean',
                                                                         'bb_provided_std', 'bb_sample_std'])
stats_check_df = pd.concat([aas_stats, abs_stats, bbs_stats], axis = 1)
print(stats_check_df.head(20))
stats_check_df.to_csv('heritability_5x5x5_stats_check_df', index=False)

# print(hetero_adh_df.iloc[0:10,:])
# print(stats_check_df.iloc[0:10,:])