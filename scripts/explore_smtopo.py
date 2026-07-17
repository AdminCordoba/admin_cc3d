import pandas as pd

sm_topo = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/resultados_topologicos_same_mean/simplices.csv')
print(sm_topo.head(50))
print(sm_topo.columns)
print(sm_topo['adh_comb'].unique())
print(sm_topo.groupby(['adh_comb', 'morphospace_type'])['radius'].unique())
print(sm_topo.groupby(['adh_comb', 'morphospace_type', 'radius'])['sim_id'].nunique().eq(100).all())
