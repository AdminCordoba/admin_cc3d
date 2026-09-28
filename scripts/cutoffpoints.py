import pandas as pd

mw_combinedK = pd.read_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/1_combined_K/mw_combined_K.csv')
mw_combinedK.drop('Unnamed: 0', axis=1, inplace=True)
print(mw_combinedK.head())

lowestp_5 = mw_combinedK.groupby('dataset').apply(lambda x: x.nsmallest(5, 'p_value'), include_groups=True).reset_index(drop=True)
lowestp_5.to_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/1_combined_K/5lowestpval.csv', index=False)

# K4 =  5 clusters, K5 = 6 clusters
k4 = mw_combinedK.groupby('dataset').apply(lambda x: x[x['K'] == 4], include_groups=True).reset_index(drop=True)
k4.to_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/1_combined_K/5clusters.csv', index=False)

k5 = mw_combinedK.groupby('dataset').apply(lambda x: x[x['K'] == 5], include_groups=True).reset_index(drop=True)
k5.to_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/1_combined_K/6clusters.csv', index=False)


mw_seplinkD = pd.read_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/2_separate_linkD/mw_separate_linkD.csv')
mw_seplinkD.drop('Unnamed: 0', axis=1, inplace=True)
print(mw_seplinkD.head())

lowestp_5 = mw_seplinkD.groupby('dataset').apply(lambda x: x.nsmallest(5, 'p_value'), include_groups=True).reset_index(drop=True)
lowestp_5.to_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/2_separate_linkD/5lowestpval.csv', index=False)


mw_sepnormD = pd.read_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/3_separate_normD/mw_separate_normD.csv')
mw_sepnormD.drop('Unnamed: 0', axis=1, inplace=True)
print(mw_sepnormD.head())

lowestp_5 = mw_sepnormD.groupby('dataset').apply(lambda x: x.nsmallest(5, 'p_value'), include_groups=True).reset_index(drop=True)
lowestp_5.to_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/3_separate_normD/5lowestpval.csv', index=False)
