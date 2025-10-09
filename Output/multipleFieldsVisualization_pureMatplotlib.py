# # For visualizing multiple fields (CellId, ClusterId)
# def visualize_all_fields(filename):
#     """
#     Visualize all three fields in the VTK file
#     """
#     mesh = pv.read(filename)
#     dims = mesh.dimensions
    
#     fields = ['CellType', 'CellId', 'ClusterId']
    
#     fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    
#     for idx, field in enumerate(fields):
#         if field in mesh.array_names:
#             data = mesh[field].reshape(dims[1], dims[0])
            
#             im = axes[idx].imshow(
#                 data,
#                 cmap='viridis' if field != 'CellType' else 'tab10',
#                 interpolation='nearest',
#                 origin='lower'
#             )
            
#             # Add grid for borders
#             axes[idx].set_xticks(np.arange(-0.5, dims[0], 1), minor=True)
#             axes[idx].set_yticks(np.arange(-0.5, dims[1], 1), minor=True)
#             axes[idx].grid(which='minor', color='gray', linestyle='-', linewidth=0.2)
#             axes[idx].tick_params(which='minor', size=0)
#             axes[idx].set_xticks([])
#             axes[idx].set_yticks([])
            
#             axes[idx].set_title(field, fontsize=14, fontweight='bold')
            
#             # Add colorbar
#             cbar = plt.colorbar(im, ax=axes[idx], fraction=0.046, pad=0.04)
#             cbar.set_label(field, rotation=270, labelpad=15)
    
#     plt.tight_layout()
#     plt.show()
    
#     return fig, axes


# # Visualize all fields
# print("\nGenerating visualization for all fields...")
# fig_all, axes_all = visualize_all_fields('sim_1_1_1_30500.vtk')

# # Optional: Save the figure
# # fig_all.savefig('all_fields_visualization.png', dpi=300, bbox_inches='tight')