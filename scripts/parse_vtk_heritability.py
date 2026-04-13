import os
import re
import numpy as np
import pandas as pd


# =============================================================================
# CONFIGURATION — only edit this line
# =============================================================================
PARENT_DIR = '/home/adminc/Documents/admin_cc3d/Output/heritability_test'
# =============================================================================


def parse_vtk(filepath):
    """Parse a structured points VTK file and return a centroid-level DataFrame."""
    with open(filepath, 'r') as f:
        content = f.read()

    lines = content.splitlines()

    # Parse header
    dims = spacing = origin = None
    for line in lines:
        if line.startswith('DIMENSIONS'):
            dims = list(map(int, line.split()[1:]))
        elif line.startswith('SPACING'):
            spacing = list(map(float, line.split()[1:]))
        elif line.startswith('ORIGIN'):
            origin = list(map(float, line.split()[1:]))
        if dims and spacing and origin:
            break

    nx, ny, nz = dims
    n_points = nx * ny * nz

    def read_field(lines, field_name):
        idx = None
        for i, line in enumerate(lines):
            if line.startswith(field_name + ' '):
                idx = i + 1
                break
        if idx is None:
            return None
        values = []
        while len(values) < n_points and idx < len(lines):
            values.extend(lines[idx].split())
            idx += 1
        return values[:n_points]

    cell_types = np.array(read_field(lines, 'CellType'), dtype=int)
    cell_ids   = np.array(read_field(lines, 'CellId'),   dtype=int)

    # Generate x/y coordinates (z is always 0, simulation is 2D)
    xs = (np.arange(nx) * spacing[0] + origin[0]).astype(int)
    ys = (np.arange(ny) * spacing[1] + origin[1]).astype(int)
    zs = (np.arange(nz) * spacing[2] + origin[2]).astype(int)

    grid_z, grid_y, grid_x = np.meshgrid(zs, ys, xs, indexing='ij')
    x_coords = grid_x.ravel()
    y_coords = grid_y.ravel()

    # --- Derive metadata from filepath ---
    filename      = os.path.basename(filepath)
    directory     = os.path.dirname(os.path.abspath(filepath))
    subsubfolder  = os.path.basename(directory)          # e.g. heritability_homo_1_1_1
    subfolder     = os.path.basename(os.path.dirname(directory))  # e.g. heritability_1_1_1

    # sim_type from sub-subfolder name
    if 'homo' in subsubfolder:
        sim_type = 'homo'
    elif 'hetero' in subsubfolder:
        sim_type = 'hetero'
    else:
        sim_type = 'unknown'

    # parameter combination from subfolder name (e.g. '1_1_1' from 'heritability_1_1_1')
    param_match = re.match(r'^heritability_(.+)$', subfolder)
    param_combo = param_match.group(1) if param_match else subfolder

    # Parse filename: sim_{adhesiveness}_{f1_}{sim_id}_{timestep}.vtk
    pattern = r'^sim_(.+?)_(f1_)?(\d{1,3})_\d+\.vtk$'
    m = re.match(pattern, filename)
    if m:
        adhesiveness = m.group(1)
        generation   = 'f1' if m.group(2) else 'parental'
        sim_id       = int(m.group(3))
    else:
        adhesiveness = None
        generation   = None
        sim_id       = None
        print(f"  WARNING: could not parse filename '{filename}'")

    # Override: homo simulations with sim_id 101-200 are always f1,
    # renumbered to 1-100 by subtracting 100.
    if sim_type == 'homo' and sim_id is not None and sim_id > 100:
        generation = 'f1'
        sim_id = sim_id - 100

    # --- Compute centroids ---
    pixel_df = pd.DataFrame({
        'cell_id':   cell_ids,
        'cell_type': cell_types,
        'x':         x_coords,
        'y':         y_coords,
    })

    # Exclude background (cell_id == 0)
    pixel_df = pixel_df[pixel_df['cell_id'] > 0]

    if pixel_df.empty:
        return pd.DataFrame()

    centroid_df = (
        pixel_df
        .groupby('cell_id', as_index=False)
        .agg(
            centroid_x=('x', 'mean'),
            centroid_y=('y', 'mean'),
            cell_type =('cell_type', 'first'),
        )
    )

    centroid_df['centroid_x'] = centroid_df['centroid_x'].round(2)
    centroid_df['centroid_y'] = centroid_df['centroid_y'].round(2)

    # Add metadata columns
    centroid_df.insert(0, 'param_combo',  param_combo)
    centroid_df.insert(1, 'sim_type',     sim_type)
    centroid_df.insert(2, 'adhesiveness', adhesiveness)
    centroid_df.insert(3, 'sim_id',       sim_id)
    centroid_df.insert(4, 'generation',   generation)
    centroid_df.insert(5, 'file_name',    filename)

    centroid_df['patient_id'] = sim_id
    centroid_df['picture_id'] = sim_id

    return centroid_df[[
        'param_combo', 'sim_type', 'adhesiveness', 'sim_id', 'generation',
        'file_name', 'centroid_x', 'centroid_y', 'cell_id', 'cell_type',
        'patient_id', 'picture_id'
    ]]


# --- Main ---
# Discover all parameter subfolders (any folder matching heritability_* directly inside PARENT_DIR)
subfolders = sorted([
    d for d in os.listdir(PARENT_DIR)
    if os.path.isdir(os.path.join(PARENT_DIR, d))
    and re.match(r'^heritability_\d', d)
])

if not subfolders:
    print(f"No heritability subfolders found under: {PARENT_DIR}")
else:
    print(f"Found {len(subfolders)} parameter subfolders.")

    for subfolder in subfolders:
        subfolder_path = os.path.join(PARENT_DIR, subfolder)
        param_combo    = re.match(r'^heritability_(.+)$', subfolder).group(1)

        # Collect all vtk files within this subfolder (both homo and hetero)
        vtk_files = [
            os.path.join(root, f)
            for root, dirs, files in os.walk(subfolder_path)
            for f in files
            if f.endswith('.vtk')
        ]

        if not vtk_files:
            print(f"\n[{subfolder}] No VTK files found, skipping.")
            continue

        print(f"\n[{param_combo}] Processing {len(vtk_files)} VTK files...")

        all_dfs = []
        for i, fp in enumerate(vtk_files):
            print(f"  ({i+1}/{len(vtk_files)}) {os.path.basename(fp)}")
            df = parse_vtk(fp)
            if not df.empty:
                all_dfs.append(df)

        if not all_dfs:
            print(f"  No valid data found for {param_combo}, skipping.")
            continue

        combined  = pd.concat(all_dfs, ignore_index=True)
        out_fname = f'heritability_centroids_{param_combo}.csv'
        out_path  = os.path.join(subfolder_path, out_fname)
        combined.to_csv(out_path, index=False)
        print(f"  Saved {len(combined):,} rows -> {out_path}")

    print("\nAll done!")
