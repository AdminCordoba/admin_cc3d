import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")  # headless rendering, avoids Qt/Wayland issues
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import seaborn as sns

heritability_topo = pd.read_csv("/home/adminc/Documents/admin_cc3d/Output/topkat_heritability/resultados_topologicos_grupos/simplices.csv")
# print(heritability_topo.head(50))
# print(heritability_topo.columns)
# print(heritability_topo['morphospace_type'].unique())
# print(heritability_topo['adh_comb'].unique())
# print(heritability_topo['cohort'].unique())
# print(heritability_topo.groupby(['adh_comb', 'morphospace_type'])['radius'].unique())
# print(heritability_topo.groupby(['adh_comb', 'morphospace_type'])['radius'].nunique())
# print(heritability_topo.groupby(['adh_comb', 'morphospace_type', 'radius'])['sim_id'].nunique().eq(200).all())
# print(heritability_topo.groupby(['adh_comb', 'morphospace_type', 'radius', 'cohort'])['sim_id'].nunique().eq(100).all())

# print('83_83_83-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "83_83_83") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('83_83_83-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "83_83_83") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())

# print('1_100_1-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "1_100_1") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('1_100_1-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "1_100_1") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())

# print('1_100_100-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "1_100_100") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('1_100_100-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "1_100_100") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())

# print('17_17_17-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "17_17_17") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('17_17_17-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "17_17_17") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())

# print('17_17_83-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "17_17_83") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('17_17_83-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "17_17_83") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())

# print('17_83_83-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "17_83_83") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('17_83_83-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "17_83_83") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())

# print('34_34_34-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "34_34_34") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('34_34_34-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "34_34_34") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())

# print('34_34_67-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "34_34_67") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('34_34_67-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "34_34_67") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())

# print('34_67_67-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "34_67_67") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('34_67_67-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "34_67_67") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())

# print('67_34_34-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "67_34_34") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('67_34_34-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "67_34_34") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())

# print('67_67_34-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "67_67_34") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('67_67_34-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "67_67_34") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())

# print('67_67_67-homo')
# print(heritability_topo[(heritability_topo["adh_comb"] == "67_67_67") & (heritability_topo["morphospace_type"] == "homo")]["radius"].unique())
# print('67_67_67-hetero')
# print(heritability_topo[(heritability_topo["adh_comb"] == "67_67_67") & (heritability_topo["morphospace_type"] == "hetero")]["radius"].unique())


# #### Stripplots ####
# INPUT_PATH = "/home/adminc/Documents/admin_cc3d/Output/topkat_heritability/resultados_topologicos_grupos/simplices.csv"
# OUTPUT_DIR = "/home/adminc/Documents/admin_cc3d/Figures/stats/heritability_topo"

# ROW_METRICS = [
#     "H0",
#     "H1",
#     "simplices_dim0",
#     "simplices_dim1",
#     "simplices_dim2",
# ]

# CELLTYPES = [
#     "A",
#     "B",
#     "A+B_sum",
#     "total",
# ]

# X_VAR = "radius"
# HUE_VAR = "morphospace_type"
# PATTERN_VAR = "cohort"
# ADH_COMB_VAR = "adh_comb"

# HUE_ORDER = [
#     "hetero",
#     "homo",
# ]

# PATTERN_ORDER = [
#     "parental",
#     "f1",
# ]

# COLORS = {
#     "hetero": "#4C72B0",   # seaborn blue
#     "homo": "#DD8452",     # seaborn orange
# }

# # Marker shape encodes cohort (hatches don't exist for scatter points)
# MARKERS = {
#     "parental": "o",
#     "f1": "^",
# }

# OFFSETS = {
#     ("hetero", "parental"): -0.33,
#     ("hetero", "f1"):       -0.18,

#     ("homo", "parental"):    0.18,
#     ("homo", "f1"):          0.33,
# }

# # Horizontal jitter half-width around each offset position
# JITTER_WIDTH = 0.05

# POINT_SIZE = 10
# POINT_ALPHA = 0.65
# POINT_LINEWIDTH = 0.4

# RNG_SEED = 0

# # Central-tendency tick overlay (drawn on top of the jittered points)
# SHOW_CENTRAL_TENDENCY = True
# CENTRAL_STAT = "median"  # "median" or "mean"
# CENTRAL_TICK_HALFWIDTH = 0.08
# CENTRAL_TICK_LINEWIDTH = 1.6
# CENTRAL_TICK_COLOR = "black"
# CENTRAL_TICK_ZORDER = 5  # above the scatter points


# def load_data(path: str) -> pd.DataFrame:
#     """Read dataframe."""
#     return pd.read_csv(path)


# def get_strip_data(df, variable, radius, morph, cohort):
#     """
#     Return all values corresponding to one group of points.
#     """
#     subset = df[
#         (df["_radius_cat"] == radius)
#         & (df[HUE_VAR] == morph)
#         & (df[PATTERN_VAR] == cohort)
#     ]
#     return subset[variable].dropna().values


# def style_points(scatter, morph):
#     """
#     Apply publication-quality styling to one group of points.
#     """
#     scatter.set_facecolor(COLORS[morph])
#     scatter.set_edgecolor("black")
#     scatter.set_linewidths(POINT_LINEWIDTH)
#     scatter.set_alpha(POINT_ALPHA)


# def draw_central_tick(ax, values, base_x):
#     """
#     Draw a short horizontal tick at the group's mean or median,
#     so central tendency stays legible even under heavy jitter.
#     """
#     if CENTRAL_STAT == "mean":
#         central = np.mean(values)
#     else:
#         central = np.median(values)

#     ax.hlines(
#         central,
#         base_x - CENTRAL_TICK_HALFWIDTH,
#         base_x + CENTRAL_TICK_HALFWIDTH,
#         colors=CENTRAL_TICK_COLOR,
#         linewidth=CENTRAL_TICK_LINEWIDTH,
#         zorder=CENTRAL_TICK_ZORDER,
#     )


# legend_handles = [
#     Line2D(
#         [0], [0],
#         marker=MARKERS["parental"],
#         linestyle="",
#         markerfacecolor=COLORS["hetero"],
#         markeredgecolor="black",
#         markersize=6,
#         label="Hetero • parental",
#     ),
#     Line2D(
#         [0], [0],
#         marker=MARKERS["f1"],
#         linestyle="",
#         markerfacecolor=COLORS["hetero"],
#         markeredgecolor="black",
#         markersize=6,
#         label="Hetero • f1",
#     ),
#     Line2D(
#         [0], [0],
#         marker=MARKERS["parental"],
#         linestyle="",
#         markerfacecolor=COLORS["homo"],
#         markeredgecolor="black",
#         markersize=6,
#         label="Homo • parental",
#     ),
#     Line2D(
#         [0], [0],
#         marker=MARKERS["f1"],
#         linestyle="",
#         markerfacecolor=COLORS["homo"],
#         markeredgecolor="black",
#         markersize=6,
#         label="Homo • f1",
#     ),
# ]

# if SHOW_CENTRAL_TENDENCY:
#     legend_handles.append(
#         Line2D(
#             [0], [0],
#             marker="_",
#             linestyle="",
#             markeredgecolor=CENTRAL_TICK_COLOR,
#             markersize=12,
#             markeredgewidth=CENTRAL_TICK_LINEWIDTH,
#             label=f"{CENTRAL_STAT.capitalize()} (tick)",
#         )
#     )


# def plot_strip_grid_for_adh_comb(df_sub, adh_comb_value, output_dir, rng):
#     """
#     Build one figure with a 5x4 grid of stripplots.

#     For each radius there are four point clusters:

#         hetero-parental
#         hetero-f1
#         homo-parental
#         homo-f1

#     Colors encode morphospace.
#     Marker shape encodes cohort.
#     """

#     n_rows = len(ROW_METRICS)
#     n_cols = len(CELLTYPES)

#     fig, axes = plt.subplots(
#         n_rows,
#         n_cols,
#         figsize=(5.6 * n_cols, 3.8 * n_rows),
#         squeeze=False,
#     )

#     df_sub = df_sub.copy()
#     df_sub["_radius_cat"] = df_sub[X_VAR].round(3)
#     radius_order = sorted(df_sub["_radius_cat"].unique())

#     for row, metric in enumerate(ROW_METRICS):
#         for col, celltype in enumerate(CELLTYPES):
#             var = f"{metric}_{celltype}"
#             ax = axes[row, col]

#             if var not in df_sub.columns:
#                 ax.axis("off")
#                 continue

#             for radius_index, radius in enumerate(radius_order):
#                 center = radius_index + 1

#                 for morph in HUE_ORDER:
#                     for cohort in PATTERN_ORDER:
#                         values = get_strip_data(
#                             df_sub,
#                             var,
#                             radius,
#                             morph,
#                             cohort,
#                         )

#                         if len(values) == 0:
#                             continue

#                         base_x = center + OFFSETS[(morph, cohort)]
#                         jitter = rng.uniform(
#                             -JITTER_WIDTH,
#                             JITTER_WIDTH,
#                             size=len(values),
#                         )
#                         xpos = base_x + jitter

#                         scatter = ax.scatter(
#                             xpos,
#                             values,
#                             s=POINT_SIZE,
#                             marker=MARKERS[cohort],
#                         )

#                         style_points(scatter, morph)

#                         if SHOW_CENTRAL_TENDENCY:
#                             draw_central_tick(ax, values, base_x)

#             ax.set_xlim(0.5, len(radius_order) + 0.5)
#             ax.set_xticks(np.arange(1, len(radius_order) + 1))
#             ax.set_xticklabels(
#                 radius_order,
#                 rotation=90,
#                 fontsize=6,
#             )

#             if row != n_rows - 1:
#                 ax.tick_params(
#                     axis="x",
#                     labelbottom=False,
#                 )

#             if row == n_rows - 1:
#                 ax.set_xlabel("Radius")

#             else:
#                 ax.set_xlabel("")

#             if col == 0:
#                 ax.set_ylabel(metric)

#             else:
#                 ax.set_ylabel("")

#             if row == 0:
#                 ax.set_title(
#                     celltype,
#                     fontsize=12,
#                     fontweight="bold",
#                 )

#             ax.grid(
#                 axis="y",
#                 alpha=0.25,
#                 linewidth=0.5,
#             )

#             ax.set_axisbelow(True)

#     fig.legend(
#         handles=legend_handles,
#         loc="upper center",
#         ncol=4,
#         frameon=False,
#         bbox_to_anchor=(0.5, 1.01),
#     )

#     fig.suptitle(
#         f"adh_comb = {adh_comb_value}",
#         fontsize=15,
#         fontweight="bold",
#         y=1.04,
#     )

#     for ax in axes.flat:
#         ax.spines["top"].set_visible(False)
#         ax.spines["right"].set_visible(False)

#     plt.tight_layout()

#     outfile = os.path.join(
#         output_dir,
#         f"topobyrad_stripplot_{adh_comb_value}.png",
#     )

#     plt.savefig(
#         outfile,
#         dpi=300,
#         bbox_inches="tight",
#     )

#     plt.close(fig)
#     print(f"Saved {outfile}")


# def main():
#     df = load_data(INPUT_PATH)

#     required = [
#         X_VAR,
#         HUE_VAR,
#         PATTERN_VAR,
#         ADH_COMB_VAR,
#     ]

#     missing = [c for c in required if c not in df.columns]

#     if len(missing) > 0:
#         raise KeyError(f"Missing required columns: {missing}")

#     df = df[
#         df[HUE_VAR].isin(HUE_ORDER)
#         &
#         df[PATTERN_VAR].isin(PATTERN_ORDER)
#     ]

#     os.makedirs(OUTPUT_DIR, exist_ok=True)

#     rng = np.random.default_rng(RNG_SEED)

#     for adh_comb_value, df_sub in df.groupby(ADH_COMB_VAR):

#         plot_strip_grid_for_adh_comb(
#             df_sub,
#             adh_comb_value,
#             OUTPUT_DIR,
#             rng,
#         )

#     print("Done.")


# if __name__ == "__main__":
#     main()


# #### Boxplots ####
# INPUT_PATH = "/home/adminc/Documents/admin_cc3d/Output/topkat_heritability/resultados_topologicos_grupos/simplices.csv"
# OUTPUT_DIR = "/home/adminc/Documents/admin_cc3d/Figures/stats/heritability_topo"

# ROW_METRICS = [
#     "H0",
#     "H1",
#     "simplices_dim0",
#     "simplices_dim1",
#     "simplices_dim2",
# ]

# CELLTYPES = [
#     "A",
#     "B",
#     "A+B_sum",
#     "total",
# ]

# X_VAR = "radius"
# HUE_VAR = "morphospace_type"
# PATTERN_VAR = "cohort"
# ADH_COMB_VAR = "adh_comb"

# HUE_ORDER = [
#     "hetero",
#     "homo",
# ]

# PATTERN_ORDER = [
#     "parental",
#     "f1",
# ]

# COLORS = {
#     "hetero": "#4C72B0",   # seaborn blue
#     "homo": "#DD8452",     # seaborn orange
# }

# HATCHES = {
#     "parental": "",
#     "f1": "///",
# }

# OFFSETS = {
#     ("hetero", "parental"): -0.33,
#     ("hetero", "f1"):       -0.18,

#     ("homo", "parental"):    0.18,
#     ("homo", "f1"):          0.33,
# }

# BOX_WIDTH = 0.12


# def load_data(path: str) -> pd.DataFrame:
#     """Read dataframe."""
#     return pd.read_csv(path)


# def get_box_data(df, variable, radius, morph, cohort):
#     """
#     Return all values corresponding to one box.
#     """
#     subset = df[
#         (df["_radius_cat"] == radius)
#         & (df[HUE_VAR] == morph)
#         & (df[PATTERN_VAR] == cohort)
#     ]
#     return subset[variable].dropna().values


# def style_box(box, morph, cohort):
#     """
#     Apply publication-quality styling to one box.
#     """
#     box.set_facecolor(COLORS[morph])
#     box.set_edgecolor("black")
#     box.set_linewidth(0.8)

#     hatch = HATCHES[cohort]

#     if hatch != "":
#         box.set_hatch(hatch)


# def style_median(line):
#     line.set_color("black")
#     line.set_linewidth(1.3)


# def style_whisker(line):
#     line.set_color("black")
#     line.set_linewidth(0.8)


# def style_cap(line):
#     line.set_color("black")
#     line.set_linewidth(0.8)


# legend_handles = [
#     Patch(
#         facecolor=COLORS["hetero"],
#         edgecolor="black",
#         hatch="",
#         label="Hetero (parental)"
#     ),

#     Patch(
#         facecolor=COLORS["hetero"],
#         edgecolor="black",
#         hatch="///",
#         label="Hetero (f1)"
#     ),

#     Patch(
#         facecolor=COLORS["homo"],
#         edgecolor="black",
#         hatch="",
#         label="Homo (parental)"
#     ),

#     Patch(
#         facecolor=COLORS["homo"],
#         edgecolor="black",
#         hatch="///",
#         label="Homo (f1)"
#     ),
# ]


# def plot_box_grid_for_adh_comb(df_sub, adh_comb_value, output_dir):
#     """
#     Build one figure with a 5x4 grid of boxplots.

#     For each radius there are four boxplots:

#         hetero-parental
#         hetero-f1
#         homo-parental
#         homo-f1

#     Colors encode morphospace.
#     Hatch pattern encodes cohort.
#     """

#     n_rows = len(ROW_METRICS)
#     n_cols = len(CELLTYPES)

#     fig, axes = plt.subplots(
#         n_rows,
#         n_cols,
#         figsize=(5.6 * n_cols, 3.8 * n_rows),
#         squeeze=False,
#     )

#     df_sub = df_sub.copy()
#     df_sub["_radius_cat"] = df_sub[X_VAR].round(3)
#     radius_order = sorted(df_sub["_radius_cat"].unique())

#     for row, metric in enumerate(ROW_METRICS):
#         for col, celltype in enumerate(CELLTYPES):
#             var = f"{metric}_{celltype}"
#             ax = axes[row, col]

#             if var not in df_sub.columns:
#                 ax.axis("off")
#                 continue

#             for radius_index, radius in enumerate(radius_order):
#                 center = radius_index + 1

#                 for morph in HUE_ORDER:
#                     for cohort in PATTERN_ORDER:
#                         values = get_box_data(
#                             df_sub,
#                             var,
#                             radius,
#                             morph,
#                             cohort,
#                         )

#                         if len(values) == 0:
#                             continue

#                         xpos = center + OFFSETS[(morph, cohort)]

#                         bp = ax.boxplot(
#                             values,
#                             positions=[xpos],
#                             widths=BOX_WIDTH,
#                             patch_artist=True,
#                             showfliers=True,
#                             manage_ticks=False,
#                         )

#                         style_box(bp["boxes"][0], morph, cohort)

#                         style_median(bp["medians"][0])

#                         for whisker in bp["whiskers"]:
#                             style_whisker(whisker)

#                         for cap in bp["caps"]:
#                             style_cap(cap)

#                         if "fliers" in bp:
#                             for flier in bp["fliers"]:
#                                 flier.set_marker(".")
#                                 flier.set_markersize(2)
#                                 flier.set_alpha(0.6)
#                                 flier.set_markeredgecolor(
#                                     COLORS[morph]
#                                 )

#             ax.set_xlim(0.5, len(radius_order) + 0.5)
#             ax.set_xticks(np.arange(1, len(radius_order) + 1))
#             ax.set_xticklabels(
#                 radius_order,
#                 rotation=90,
#                 fontsize=6,
#             )

#             if row != n_rows - 1:
#                 ax.tick_params(
#                     axis="x",
#                     labelbottom=False,
#                 )

#             if row == n_rows - 1:
#                 ax.set_xlabel("Radius")

#             else:
#                 ax.set_xlabel("")

#             if col == 0:
#                 ax.set_ylabel(metric)

#             else:
#                 ax.set_ylabel("")

#             if row == 0:
#                 ax.set_title(
#                     celltype,
#                     fontsize=12,
#                     fontweight="bold",
#                 )

#             ax.grid(
#                 axis="y",
#                 alpha=0.25,
#                 linewidth=0.5,
#             )

#             ax.set_axisbelow(True)

#     legend_handles = [

#         Patch(
#             facecolor=COLORS["hetero"],
#             edgecolor="black",
#             hatch="",
#             label="Hetero • parental",
#         ),

#         Patch(
#             facecolor=COLORS["hetero"],
#             edgecolor="black",
#             hatch="///",
#             label="Hetero • f1",
#         ),

#         Patch(
#             facecolor=COLORS["homo"],
#             edgecolor="black",
#             hatch="",
#             label="Homo • parental",
#         ),

#         Patch(
#             facecolor=COLORS["homo"],
#             edgecolor="black",
#             hatch="///",
#             label="Homo • f1",
#         ),
#     ]

#     fig.legend(
#         handles=legend_handles,
#         loc="upper center",
#         ncol=4,
#         frameon=False,
#         bbox_to_anchor=(0.5, 1.01),
#     )

#     fig.suptitle(
#         f"adh_comb = {adh_comb_value}",
#         fontsize=15,
#         fontweight="bold",
#         y=1.04,
#     )

#     for ax in axes.flat:
#         ax.spines["top"].set_visible(False)
#         ax.spines["right"].set_visible(False)

#     plt.tight_layout()

#     outfile = os.path.join(
#         output_dir,
#         f"topobyrad_boxplot_{adh_comb_value}.png",
#     )

#     plt.savefig(
#         outfile,
#         dpi=300,
#         bbox_inches="tight",
#     )

#     plt.close(fig)
#     print(f"Saved {outfile}")


# def main():
#     df = load_data(INPUT_PATH)

#     required = [
#         X_VAR,
#         HUE_VAR,
#         PATTERN_VAR,
#         ADH_COMB_VAR,
#     ]

#     missing = [c for c in required if c not in df.columns]

#     if len(missing) > 0:
#         raise KeyError(f"Missing required columns: {missing}")

#     df = df[
#         df[HUE_VAR].isin(HUE_ORDER)
#         &
#         df[PATTERN_VAR].isin(PATTERN_ORDER)
#     ]

#     os.makedirs(OUTPUT_DIR, exist_ok=True)

#     for adh_comb_value, df_sub in df.groupby(ADH_COMB_VAR):

#         plot_box_grid_for_adh_comb(
#             df_sub,
#             adh_comb_value,
#             OUTPUT_DIR,
#         )

#     print("Done.")


# if __name__ == "__main__":
#     main()


# #### P-vals plots ####

# CELLTYPES = ["A", "B", "A.B_sum", "total"]

# pval_palette = {
#     '≤ 0.01':          'red',
#     '0.01 < p ≤ 0.05': 'orange',
#     '> 0.05':          'steelblue'
# }
