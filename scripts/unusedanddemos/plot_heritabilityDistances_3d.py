import numpy as np
import matplotlib
#matplotlib.use('Agg')
import matplotlib.pyplot as plt
matplotlib.use('TkAgg')
import plotly.graph_objects as go
import pandas as pd


mw_results_samemean_distances = pd.read_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/6_heritability_distances/25adhcombs/mw_results.csv')

heritability_combs = [[1, 1, 1], [100, 1, 1], [1, 100, 1], [100, 100, 1], [1, 1, 100], [100, 1, 100], [1, 100, 100], [100, 100, 100],
              [17, 17, 17], [83, 17, 17], [17, 83, 17], [83, 83, 17], [17, 17, 83], [83, 17, 83], [17, 83, 83], [83, 83, 83],
              [34, 34, 34], [67, 34, 34], [34, 67, 34], [67, 67, 34], [34, 34, 67], [67, 34, 67], [34, 67, 67], [67, 67, 67],
              [50, 50, 50]]

# series with the counts per group where p_val is <= 0.05
significance_count = mw_results_samemean_distances.groupby('adh_comb')['p_value'].agg(lambda x: (x <= 0.05).sum())

coords = np.array(heritability_combs)
labels = ['_'.join(map(str, c)) for c in heritability_combs]
x, y, z = coords[:, 0], coords[:, 1], coords[:, 2]
#colors = np.sqrt(x**2 + y**2 + z**2)

fig = go.Figure(data=[go.Scatter3d(
    x=x, y=y, z=z,
    mode='markers+text',
    text=labels,
    textposition='top center',
    marker=dict(
        size=8,
        color=significance_count,
        colorscale='Viridis',
        colorbar=dict(title='Num of tests with pval <= 0.05 /6'),
        opacity=0.85,
    )
)])

fig.update_layout(
    title='Samemean distances',
    scene=dict(
        xaxis_title='X',
        yaxis_title='Y',
        zaxis_title='Z',
    ),
    margin=dict(l=0, r=0, b=0, t=40)
)

fig.show()