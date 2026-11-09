import os
import re
import numpy as np
import pandas as pd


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
        """Find and read a field's flat data."""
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

    cell_type_raw = read_field(lines, 'CellType')
    cell_id_raw   = read_field(lines, 'CellId')

    cell_types = np.array(cell_type_raw, dtype=int)
    cell_ids   = np.array(cell_id_raw,   dtype=int)

    # Generate x/y coordinates (z is always 0, simulation is 2D)
    xs = (np.arange(nx) * spacing[0] + origin[0]).astype(int)
    ys = (np.arange(ny) * spacing[1] + origin[1]).astype(int)
    zs = (np.arange(nz) * spacing[2] + origin[2]).astype(int)

    grid_z, grid_y, grid_x = np.meshgrid(zs, ys, xs, indexing='ij')
    x_coords = grid_x.ravel()
    y_coords = grid_y.ravel()

    # --- Derive metadata from filepath ---
    filename  = os.path.basename(filepath)
    directory = os.path.dirname(os.path.abspath(filepath))

    # Subfolder -> simulation type
    if 'evol_homo_test' in directory:
        sim_type = 'homo'
    elif 'evol_hetero_test' in directory:
        sim_type = 'hetero'
    else:
        sim_type = 'unknown'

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
    # and their sim_id is renumbered to 1-100 by subtracting 100.
    if sim_type == 'homo' and sim_id is not None and sim_id > 100:
        generation = 'f1'
        sim_id = sim_id - 100

    # --- Compute centroids ---
    # Build a pixel-level dataframe, then group by cell_id to get mean x and y.
    # Exclude cell_id == 0 (background / medium has no meaningful centroid).
    pixel_df = pd.DataFrame({
        'cell_id':   cell_ids,
        'cell_type': cell_types,
        'x':         x_coords,
        'y':         y_coords,
    })

    # Keep only actual cells (cell_id > 0)
    pixel_df = pixel_df[pixel_df['cell_id'] > 0]

    if pixel_df.empty:
        return pd.DataFrame()   # skip files with no cells

    # For each cell_id, centroid = mean of all pixel coordinates that belong to it.
    # cell_type is the same for all pixels of a given cell_id, so we take the first.
    centroid_df = (
        pixel_df
        .groupby('cell_id', as_index=False)
        .agg(
            centroid_x=('x', 'mean'),
            centroid_y=('y', 'mean'),
            cell_type=('cell_type', 'first'),
        )
    )

    # Round centroids to 2 decimal places
    centroid_df['centroid_x'] = centroid_df['centroid_x'].round(2)
    centroid_df['centroid_y'] = centroid_df['centroid_y'].round(2)

    # Add metadata columns
    centroid_df.insert(0, 'sim_type',     sim_type)
    centroid_df.insert(1, 'adhesiveness', adhesiveness)
    centroid_df.insert(2, 'sim_id',       sim_id)
    centroid_df.insert(3, 'generation',   generation)
    centroid_df.insert(4, 'file_name',    filename)

    # Add patient_id and picture_id as mirrors of sim_id
    centroid_df['patient_id'] = sim_id
    centroid_df['picture_id'] = sim_id

    # Final column order
    centroid_df = centroid_df[[
        'sim_type', 'adhesiveness', 'sim_id', 'generation',
        'file_name', 'centroid_x', 'centroid_y', 'cell_id', 'cell_type',
        'patient_id', 'picture_id'
    ]]

    return centroid_df


# --- Main ---
# Only change this: set the parent 'Output' directory.
# os.walk will recursively find every .vtk file in all subdirectories beneath it.
parent_dir = '/home/adminc/Documents/admin_cc3d/Output/evol_test'

vtk_files = [
    os.path.join(root, file)
    for root, dirs, files in os.walk(parent_dir)
    for file in files
    if file.endswith('.vtk')
]

if not vtk_files:
    print(f"No VTK files found under: {parent_dir}")
else:
    print(f"Found {len(vtk_files)} VTK files. Starting processing...")
    all_dfs = []
    for i, fp in enumerate(vtk_files):
        print(f"Processing ({i+1}/{len(vtk_files)}): {os.path.basename(fp)}")
        df = parse_vtk(fp)
        if not df.empty:
            all_dfs.append(df)

    combined = pd.concat(all_dfs, ignore_index=True)
    out_path = os.path.join(parent_dir, 'evoltest_centroids.csv')
    combined.to_csv(out_path, index=False)
    print(f"\nDone! Saved {len(combined):,} rows (one per cell per simulation) to {out_path}")
    print(combined.head(10).to_string())
