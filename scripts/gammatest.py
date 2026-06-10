from scipy.stats import gamma
import numpy as np

vals = gamma.rvs(1, loc=0, scale=1, size=1000)
print(f'alpha=1, tetha=1: mean={np.mean(vals)}')
print(f'alpha=1, tetha=1: std={np.var(vals)}')

vals = gamma.rvs(1, loc=0, scale=100, size=1000)
print(f'alpha=1, tetha=100, mean={np.mean(vals)}')
print(f'alpha=1, tetha=100, std={np.var(vals)}')


'''
std = 20
variance = std**2

hetero_adh = []
stats_check = []

# Get means from adhvalues script, draw values from distribution, store them and store their stats to
# compare with desired means and stds
for n in range(len(random_combs)):
    for o in range(100):
        sublist =[]
        stats = []

        # jaa
        media = random_combs[n][0]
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
        media = random_combs[n][1]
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
        media = random_combs[n][2]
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
print(hetero_adh_df)
hetero_adh_df.to_csv('samemean_hetero_adh_df', index=False)

flattened_stats = pd.DataFrame([row for row in stats_check])
aas_stats = pd.DataFrame(flattened_stats.iloc[:, 0].tolist(), columns = ['aa_provided_mean', 'aa_sample_mean',
                                                                         'aa_provided_std', 'aa_sample_std'])
abs_stats = pd.DataFrame(flattened_stats.iloc[:, 1].tolist(), columns = ['ab_provided_mean', 'ab_sample_mean',
                                                                         'ab_provided_std', 'ab_sample_std'])
bbs_stats = pd.DataFrame(flattened_stats.iloc[:, 2].tolist(), columns = ['bb_provided_mean', 'bb_sample_mean',
                                                                         'bb_provided_std', 'bb_sample_std'])
stats_check_df = pd.concat([aas_stats, abs_stats, bbs_stats], axis = 1)
print(stats_check_df)
stats_check_df.to_csv('samemean_stats_check_df', index=False)
'''