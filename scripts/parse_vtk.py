import os
import re
import numpy as np
import pandas as pd


def parse_vtk(filepath):
    """Parse a structured points VTK file and return a DataFrame."""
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
    cell_id_raw = read_field(lines, 'CellId')

    cell_types = np.array(cell_type_raw, dtype=int)
    cell_ids = np.array(cell_id_raw, dtype=int)

    # Generate coordinates: STRUCTURED_POINTS layout is x-fastest, then y, then z
    xs = (np.arange(nx) * spacing[0] + origin[0]).astype(int)
    ys = (np.arange(ny) * spacing[1] + origin[1]).astype(int)
    zs = (np.arange(nz) * spacing[2] + origin[2]).astype(int)

    # meshgrid in VTK order: x varies fastest
    grid_z, grid_y, grid_x = np.meshgrid(zs, ys, xs, indexing='ij')
    x_coords = grid_x.ravel()
    y_coords = grid_y.ravel()
    z_coords = grid_z.ravel()

    # --- Derive metadata from filepath ---

    filename = os.path.basename(filepath)
    directory = os.path.dirname(os.path.abspath(filepath))

    # Subfolder -> simulation type ('homo' or 'hetero')
    if 'evol_homo_test' in directory:
        sim_type = 'homo'
    elif 'evol_hetero_test' in directory:
        sim_type = 'hetero'
    else:
        sim_type = 'unknown'

    # Parse filename: sim_{adhesiveness}_{f1_}_{sim_id}_{timestep}.vtk
    # adhesiveness : everything between 'sim_' and the optional '_f1_' / sim_id
    # generation   : 'f1' if '_f1_' present, otherwise 'parental'
    # sim_id       : integer 1-200 immediately before the timestep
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
        
    # Override rule: all homo simulations with sim_id 101-200 are f1,
    # regardless of whether '_f1_' appears in the filename.
    if sim_type == 'homo' and sim_id is not None and sim_id > 100:
        generation = 'f1'

    df = pd.DataFrame({
        'sim_type':     sim_type,
        'adhesiveness': adhesiveness,
        'sim_id':       sim_id,
        'generation':   generation,
        'file_name':    filename,
        'x':            x_coords,
        'y':            y_coords,
        'z':            z_coords,
        'cell_id':      cell_ids,
        'cell_type':    cell_types,
    })

    return df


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
        all_dfs.append(df)

    combined = pd.concat(all_dfs, ignore_index=True)
    out_path = os.path.join(parent_dir, 'evoltest_combined.csv')
    combined.to_csv(out_path, index=False)
    print(f"\nDone! Saved {len(combined):,} rows to {out_path}")
    print(combined.head())
