import numpy as np
import matplotlib
#matplotlib.use('Agg')
import matplotlib.pyplot as plt
matplotlib.use('TkAgg')
import plotly.graph_objects as go
import pandas as pd

'''
adh_combs = ['1_1_100', '1_50_100', '1_50_50', '25_1_100', '25_25_100',
             '25_75_100', '50_25_1', '50_50_50', '50_75_1', '75_1_75']

# Parse the strings into coordinate arrays
coords = np.array([list(map(int, s.split('_'))) for s in adh_combs])
x, y, z = coords[:, 0], coords[:, 1], coords[:, 2]

colors = np.sqrt(x**2 + y**2 + z**2)

fig = plt.figure(figsize=(10, 8))
ax = fig.add_subplot(projection='3d')

scatter = ax.scatter(x, y, z, c=colors, cmap='viridis', s=60, alpha=0.8)

colorbar = fig.colorbar(scatter, ax=ax, pad=0.1)
colorbar.set_label('Distance from Origin')

# Annotate each point with its label
for label, xi, yi, zi in zip(adh_combs, x, y, z):
    ax.text(xi, yi, zi, f' {label}', fontsize=7, alpha=0.75)

ax.set_title('ADH Combinations — 3D Scatter')
ax.set_xlabel('AA')
ax.set_ylabel('AB')
ax.set_zlabel('BB')

plt.tight_layout()
plt.savefig('/home/adminc/Documents/admin_cc3d/Figures/stats/samemean_distances/3dplot.png', dpi=150, bbox_inches='tight')
'''


mw_results_samemean_distances = pd.read_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/4_samemean_distances/10adhcomb/mw_results.csv')
adh_combs = ['1_1_100', '1_50_100', '1_50_50', '25_1_100', '25_25_100',
             '25_75_100', '50_25_1', '50_50_50', '50_75_1', '75_1_75']

# series with the counts per group where p_val is <= 0.05
significance_count = mw_results_samemean_distances.groupby('adh_comb')['p_value'].agg(lambda x: (x <= 0.05).sum())

coords = np.array([list(map(int, s.split('_'))) for s in adh_combs])
x, y, z = coords[:, 0], coords[:, 1], coords[:, 2]
#colors = np.sqrt(x**2 + y**2 + z**2)

fig = go.Figure(data=[go.Scatter3d(
    x=x, y=y, z=z,
    mode='markers+text',
    text=adh_combs,
    textposition='top center',
    marker=dict(
        size=8,
        color=significance_count,
        colorscale='Viridis',
        colorbar=dict(title='Num of tests with pval <= 0.05 /12'),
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
