from scipy.stats import gamma
import numpy as np
import pandas as pd
from hetero_names import sorted_js

#################################################################################
# Draw heterogeneity values from distribution using homogeneous values as means #
#################################################################################

# Set standard deviation, formulas to estimate distribution parameters and lists to store values
media = 20
std = 20
variance = std**2
tetha = variance/media
alpha = (media**2)/variance
print(alpha)
print(tetha)

'''
hetero_adh = []
stats_check = []

# Get means from adhvalues script, draw values from distribution, store them and store their stats to
# compare with desired means and stds
for n in range(2):
    sublist =[]
    stats = []

    # jaa
    num_samples = 3
    random_values_array = np.round(gamma.rvs(alpha, loc=0, scale = tetha, size = num_samples), 2)

    sample_mean = np.mean(random_values_array)
    sample_std = np.std(random_values_array)
    stats.append([media, sample_mean, std, sample_std])

    random_values_array = random_values_array.tolist()
    sublist.append(random_values_array)

    #jab
    num_samples = 4
    random_values_array = np.round(gamma.rvs(alpha, loc=0, scale = tetha, size = num_samples), 2)

    sample_mean = np.mean(random_values_array)
    sample_std = np.std(random_values_array)
    stats.append([media, sample_mean, std, sample_std])

    random_values_array = random_values_array.tolist()
    sublist.append(random_values_array)
    
    #jbb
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
hetero_adh_df.to_csv('heteroAdh_singleSim_50', index=False)

flattened_stats = pd.DataFrame([row for row in stats_check])
aas_stats = pd.DataFrame(flattened_stats.iloc[:, 0].tolist(), columns = ['aa_provided_mean', 'aa_sample_mean',
                                                                         'aa_provided_std', 'aa_sample_std'])
abs_stats = pd.DataFrame(flattened_stats.iloc[:, 1].tolist(), columns = ['ab_provided_mean', 'ab_sample_mean',
                                                                         'ab_provided_std', 'ab_sample_std'])
bbs_stats = pd.DataFrame(flattened_stats.iloc[:, 2].tolist(), columns = ['bb_provided_mean', 'bb_sample_mean',
                                                                         'bb_provided_std', 'bb_sample_std'])
stats_check_df = pd.concat([aas_stats, abs_stats, bbs_stats], axis = 1)
stats_check_df.to_csv('statsCheck_singleSim_50', index=False)

# print(hetero_adh_df.iloc[0:10,:])
# print(stats_check_df.iloc[0:10,:])
'''