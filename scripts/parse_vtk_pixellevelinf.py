import os
import re
import numpy as np
import pandas as pd


# =============================================================================
# CONFIGURATION — only edit this line
# =============================================================================
VIS_CHECK_DIR = '/home/adminc/Documents/admin_cc3d/Output/same_mean_test/5x5x5/vis_check'
# =============================================================================


def parse_vtk(filepath):
    """Parse a structured points VTK file and return a pixel-level DataFrame."""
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

    # Generate x/y coordinates (simulation is 2D, z is always 0)
    xs = (np.arange(nx) * spacing[0] + origin[0]).astype(int)
    ys = (np.arange(ny) * spacing[1] + origin[1]).astype(int)
    zs = (np.arange(nz) * spacing[2] + origin[2]).astype(int)

    grid_z, grid_y, grid_x = np.meshgrid(zs, ys, xs, indexing='ij')
    x_coords = grid_x.ravel()
    y_coords = grid_y.ravel()

    # --- Derive metadata from filename ---
    filename = os.path.basename(filepath)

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

    df = pd.DataFrame({
        'adhesiveness': adhesiveness,
        'sim_id':       sim_id,
        'generation':   generation,
        'file_name':    filename,
        'x':            x_coords,
        'y':            y_coords,
        'cell_id':      cell_ids,
        'cell_type':    cell_types,
    })

    return df


# --- Main ---
vtk_files = [
    os.path.join(VIS_CHECK_DIR, f)
    for f in os.listdir(VIS_CHECK_DIR)
    if f.endswith('.vtk')
]

if not vtk_files:
    print(f"No VTK files found under: {VIS_CHECK_DIR}")
else:
    print(f"Found {len(vtk_files)} VTK files. Starting processing...")
    all_dfs = []
    for i, fp in enumerate(vtk_files):
        print(f"  ({i+1}/{len(vtk_files)}) {os.path.basename(fp)}")
        df = parse_vtk(fp)
        all_dfs.append(df)

    combined = pd.concat(all_dfs, ignore_index=True)
    out_path = os.path.join(VIS_CHECK_DIR, 'vis_check_pixellevel.csv')
    combined.to_csv(out_path, index=False)
    print(f"\nDone! Saved {len(combined):,} rows to {out_path}")
    print(combined.head(5).to_string(index=False))
