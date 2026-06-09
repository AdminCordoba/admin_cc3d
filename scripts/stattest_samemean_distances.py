import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
#######################################################
######## Evaluation of morphogenetic potential ########
#######################################################

#### Statistical test for same_mean matrix distances ####

distances_df = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/rips/matrix_distances.csv')
print(distances_df.head())
print(distances_df.shape)
print(distances_df['adh_comb'].unique())
print(distances_df['sim1'].unique())
print(distances_df['sim2'].unique())
print(distances_df['h0_distance'].dtype)
print(distances_df['h1_distance'].dtype)
print(distances_df.isna().any().any())

def get_type(val):
    parts = val.split('_')
    return 'float' if all('.' in p for p in parts) else 'int'

def get_comparison(row):
    t1 = get_type(row['sim1'])
    t2 = get_type(row['sim2'])
    if t1 == 'float' and t2 == 'float':
        return 'hetero-hetero'
    elif t1 == 'int' and t2 == 'int':
        return 'homo-homo'
    else:
        return 'homo-hetero'

distances_df['comparison'] = distances_df.apply(get_comparison, axis=1)
print(distances_df.head())
distances_df.to_csv('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/rips/matrix_distances.csv', index=False)


## Histograms
base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/samemean_distances/'
my_palette = {'hetero-hetero': 'limegreen', 'homo-homo': 'dodgerblue', 'homo-hetero': 'tomato'}

adh_categories = sorted(distances_df['adh_comb'].unique())

fig, axes = plt.subplots(5, 4, figsize=(20, 25))
axes = axes.flatten()

for i, adh in enumerate(adh_categories):
    subset = distances_df[distances_df['adh_comb'] == adh]

    sns.histplot(data=subset, x='h0_distance', hue='comparison', multiple='dodge', ax=axes[i * 2],
                 alpha=0.6, bins=20, palette=my_palette)
    axes[i * 2].set_title(f'{adh} — h0_distance')

    sns.histplot(data=subset, x='h1_distance', hue='comparison', multiple='dodge', ax=axes[i * 2 + 1],
                 alpha=0.6, bins=20, palette=my_palette)
    axes[i * 2 + 1].set_title(f'{adh} — h1_distance')

    # remove individual legends except for the last pair
    if i < len(adh_categories) - 1:
        axes[i * 2].get_legend().remove()
        axes[i * 2 + 1].get_legend().remove()

# move the last legend to outside the plot as a shared legend
legend = axes[-1].get_legend()
handles, labels = axes[-1].get_legend_handles_labels()
legend.remove()
fig.legend(handles=handles, labels=labels, loc='lower center', ncol=3,
           fontsize=12, bbox_to_anchor=(0.5, -0.02))

plt.suptitle('h0 and h1 distances', fontsize=16, y=1.01)
plt.tight_layout()
plt.savefig(base_path + 'histograms.png', bbox_inches='tight')
plt.close()
