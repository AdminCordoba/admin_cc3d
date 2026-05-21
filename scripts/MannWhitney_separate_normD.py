import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu
import numpy as np

#### Evaluation of morphogenetic potential ####
## Mann Whitney test for Overall morphospaces comparison - Separate-normalizedD dataset ##
separate_linkD = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_linkDistance/separate_linkD.csv')
separate_linkD.columns = ['morphospace_id', 'case', 'dim', 'linkage', 'clusters', 'linkage_distance']
print(separate_linkD.head())
print(separate_linkD.shape)
# print(separate_linkD['celltype'].unique())
# print(separate_linkD['dim'].unique())
# print(separate_linkD['linkage'].unique())
print(separate_linkD['linkage_distance'].dtype)
print(separate_linkD['linkage_distance'].nunique())
print(separate_linkD['linkage_distance'].min())
print(separate_linkD['linkage_distance'].max())
print(separate_linkD.isna().any().any())




