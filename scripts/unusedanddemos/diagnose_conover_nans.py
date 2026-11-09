# Diagnostic for Conover NaNs
import pandas as pd
pd.set_option('display.max_rows', None)
import numpy as np

bettifrombd_df = pd.read_csv("/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/bettifrombd.csv")
conover = pd.read_csv("/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/conover_results.csv")

print(conover[conover.isna().any(axis=1)])
print(conover[(conover['n_homo'] < 100) | (conover['n_hetero'] < 100)])

# print(bettifrombd_df[(bettifrombd_df['adh_comb'] == '1_1_100') &
#                          (bettifrombd_df['celltype'] == 'A') & 
#                          (bettifrombd_df['dimension'] == 1) & 
#                          (bettifrombd_df['radius'] == 8.648545)])

# print(samemean_bd[(samemean_bd['adh_comb'] == '1_1_100') &
#                    (samemean_bd['celltype'] == 'A') &
#                    (samemean_bd['dimension'] == 1) &
#                    (samemean_bd['birth'] <= 8.648545) &
#                    (samemean_bd['death'] > 8.648545)])


nan_rows = conover[conover['p_value'].isna()].copy()

diagnostics = []
for _, row in nan_rows.iterrows():
    subset = bettifrombd_df[
        (bettifrombd_df['adh_comb'] == row['adh_comb']) &
        (bettifrombd_df['celltype'] == row['celltype']) &
        (bettifrombd_df['dimension'] == row['dimension']) &
        (np.isclose(bettifrombd_df['radius'], row['radius'], atol=1e-6))
    ]

    homo = subset.loc[subset['morphospace_type'] == 'homo', 'Betti']
    hetero = subset.loc[subset['morphospace_type'] == 'hetero', 'Betti']
    combined = pd.concat([homo, hetero])

    diagnostics.append({
        'adh_comb': row['adh_comb'],
        'celltype': row['celltype'],
        'dimension': row['dimension'],
        'radius': row['radius'],
        'n_homo': len(homo),
        'n_hetero': len(hetero),
        'homo_all_same': homo.nunique(dropna=False) <= 1,
        'hetero_all_same': hetero.nunique(dropna=False) <= 1,
        'combined_all_same': combined.nunique(dropna=False) <= 1,
        'combined_unique_vals': sorted(combined.unique().tolist()),
        'has_nan_in_betti': combined.isna().any(),
    })

diag_df = pd.DataFrame(diagnostics)
print(diag_df)