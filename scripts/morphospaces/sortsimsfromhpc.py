"""
Sorts batch simulation outputs (.vtk files) and
their matching finish_cells_<row_idx>.csv files into the pre-existing
same_mean_test/5x5x5/samemean_<aa>_<ab>_<bb>/ folders.

BACKGROUND
----------
The batch run mixed all 12500 simulations (125 adhesion combs x 100 reps)
into a single flat output directory instead of writing them into the
intended samemean_<jaa>_<jab>_<jbb>/ subfolders. Each output vtk filename
encodes the row of hetero_adh_df that generated it:

    sim_{a1a1}_{a1a2}_{a2a2}_{a1b1}_{a1b2}_{a2b1}_{a2b2}_{b1b1}_{b1b2}_{b2b2}_{row_idx}_{other}.vtk

`row_idx` is the 0-based row of hetero_adh_df. Rows are grouped in blocks
of SIMS_PER_COMBO (100), in the exact order
itertools.product(ADH_VALUES, repeat=3) produces (aa outer loop, bb inner
loop -> fastest-changing) — that's how the original batch script built its
combo list. So folder membership is recoverable purely from row_idx:

    combo_index = row_idx // SIMS_PER_COMBO
    aa, ab, bb  = combs[comb_index]
    folder      = f"samemean_{aa}_{ab}_{bb}"

Two candidate hetero_adh_df / stats_check_df file pairs were floating
around (hetero_adh_df.csv vs samemean_hetero_adh_df, and their
stats_check counterparts). Before sorting anything, this script verifies
which pair is the real one by checking a sample of actual vtk filenames
against each candidate's rows, and only proceeds with the pair that
matches.

Every file is additionally cross-checked two ways before it's moved:
  1. the 10 adhesion values in the filename must match hetero_adh_df at
     row_idx (confirms row_idx parsing + confirms which hetero_adh_df is
     correct, per-file)
  2. stats_check_df's provided means at row_idx must match the folder's
     (aa, ab, bb) (confirms the folder assignment independently)
Anything that fails either check is left in place and logged instead of
being moved, so nothing gets silently misfiled.

USAGE
-----
1. Edit the CONFIG block below (paths, ACTION).
2. First run with DRY_RUN = True. Inspect sort_manifest.csv (what would
   move where) and sort_errors.log (anything skipped, and why).
3. If it looks right, set DRY_RUN = False and rerun to actually move
   the files.
"""

import os
import re
import csv
import shutil

import numpy as np
import pandas as pd
from adhvalues import combs

# Directory currently holding all 12500 mixed-together .vtk files, the
# finish_cells_<row_idx>.csv files, and the hetero_adh_df / stats_check_df
# csvs. Adjust if those csvs actually live somewhere else.
SOURCE_DIR = "/home/adminc/Documents/admin_cc3d/Output/same_mean_test/5x5x5/resultados_20260812"

# Base directory that already contains the samemean_<aa>_<ab>_<bb>/ folders
# (created by the homo_morphospace run).
DEST_BASE_DIR = "/home/adminc/Documents/admin_cc3d/Output/same_mean_test/5x5x5"

# Candidate (path, label) pairs to verify between. Add/remove as needed.
HETERO_ADH_CANDIDATES = [
    (os.path.join(SOURCE_DIR, "hetero_adh_df.csv"), "hetero_adh_df.csv"),
    (os.path.join(SOURCE_DIR, "samemean_hetero_adh_df"), "samemean_hetero_adh_df"),
]
# Each hetero_adh_df label maps to its paired stats_check_df file.
STATS_CHECK_FOR_LABEL = {
    "hetero_adh_df.csv": os.path.join(SOURCE_DIR, "stats_check_df.csv"),
    "samemean_hetero_adh_df": os.path.join(SOURCE_DIR, "samemean_stats_check_df"),
}

ADH_VALUES = [1, 25, 50, 75, 100]          # possible provided means (aa, ab, bb)
SIMS_PER_COMBO = 100                        # reps per (aa, ab, bb) combo
ADH_COLUMNS = ['a1a1', 'a1a2', 'a2a2', 'a1b1', 'a1b2',
               'a2b1', 'a2b2', 'b1b1', 'b1b2', 'b2b2']
FLOAT_TOL = 0.005                           # tolerance matching 2-decimal values

DRY_RUN = False                              # set False once manifest looks right
ACTION = "move"                             # "move" or "copy"

MANIFEST_PATH = os.path.join(SOURCE_DIR, "sort_manifest.csv")
LOG_PATH = os.path.join(SOURCE_DIR, "sort_errors.log")
VERIFY_SAMPLE_SIZE = 200                    # how many vtks to sample when
                                             # deciding which hetero_adh_df is real
# ─────────────────────────────────────────────────────────────────────

VTK_RE = re.compile(r'^sim_(.+)\.vtk$')
FINISH_RE = re.compile(r'^finish_cells_(\d+)\.csv$')


def folder_for_row(row_idx, combos):
    combo_idx = row_idx // SIMS_PER_COMBO
    if combo_idx >= len(combos):
        raise ValueError(f"row_idx {row_idx} is out of range for {len(combos)} combos")
    aa, ab, bb = combos[combo_idx]
    return f"samemean_{aa}_{ab}_{bb}", (aa, ab, bb)


def parse_vtk_filename(fname):
    """Returns (adhesion_values: np.ndarray[10], row_idx: int, tail: str) or None."""
    m = VTK_RE.match(fname)
    if not m:
        return None
    tokens = m.group(1).split('_')
    if len(tokens) != len(ADH_COLUMNS) + 2:
        return None
    try:
        values = np.array([float(t) for t in tokens[:len(ADH_COLUMNS)]])
        row_idx = int(tokens[-2])
        tail = tokens[-1]
    except ValueError:
        return None
    return values, row_idx, tail


def pick_correct_hetero_adh(sample_files):
    """Decides which candidate hetero_adh_df actually generated these vtks."""
    parsed = [p for p in (parse_vtk_filename(f) for f in sample_files) if p is not None]
    if not parsed:
        raise RuntimeError("Could not parse any sample vtk filenames to verify hetero_adh_df.")

    print(f"Verifying hetero_adh_df identity against {len(parsed)} sample vtk filenames...")
    best_label, best_df, best_score = None, None, -1.0
    for path, label in HETERO_ADH_CANDIDATES:
        if not os.path.exists(path):
            print(f"  [skip] {label}: not found at {path}")
            continue
        df = pd.read_csv(path)
        hits = 0
        for values, row_idx, _tail in parsed:
            if row_idx >= len(df):
                continue
            row = df.iloc[row_idx][ADH_COLUMNS].to_numpy(dtype=float)
            if np.allclose(row, values, atol=FLOAT_TOL):
                hits += 1
        score = hits / len(parsed)
        print(f"  {label}: {hits}/{len(parsed)} match ({score:.0%})")
        if score > best_score:
            best_label, best_df, best_score = label, df, score

    if best_score < 0.99:
        raise RuntimeError(
            f"No candidate hetero_adh_df matched the sample well enough "
            f"(best: {best_label} at {best_score:.0%}). Stopping — check files manually."
        )
    print(f"  -> using '{best_label}' ({best_score:.0%} match)\n")
    return best_label, best_df


def main():
    assert len(combs) == len(ADH_VALUES) ** 3

    all_vtks = sorted(f for f in os.listdir(SOURCE_DIR) if f.endswith('.vtk'))
    if not all_vtks:
        raise RuntimeError(f"No .vtk files found in {SOURCE_DIR}")

    step = max(1, len(all_vtks) // VERIFY_SAMPLE_SIZE)
    sample = all_vtks[::step][:VERIFY_SAMPLE_SIZE]
    hetero_label, hetero_df = pick_correct_hetero_adh(sample)
    stats_df = pd.read_csv(STATS_CHECK_FOR_LABEL[hetero_label])

    print(f"Sorting {len(all_vtks)} vtk files...")

    manifest_rows = []
    errors = []

    for fname in all_vtks:
        parsed = parse_vtk_filename(fname)
        if parsed is None:
            errors.append(f"{fname}: could not parse filename")
            continue
        values, row_idx, _tail = parsed

        if row_idx >= len(hetero_df):
            errors.append(f"{fname}: row_idx {row_idx} out of range for hetero_adh_df")
            continue

        # cross-check 1: filename adhesion values vs hetero_adh_df row
        df_row = hetero_df.iloc[row_idx][ADH_COLUMNS].to_numpy(dtype=float)
        if not np.allclose(df_row, values, atol=FLOAT_TOL):
            errors.append(f"{fname}: adhesion values don't match hetero_adh_df row {row_idx}")
            continue

        try:
            folder, (aa, ab, bb) = folder_for_row(row_idx, combs)
        except ValueError as e:
            errors.append(f"{fname}: {e}")
            continue

        # cross-check 2: stats_check_df provided means agree with folder combo
        srow = stats_df.iloc[row_idx]
        if not (srow['aa_provided_mean'] == aa and
                srow['ab_provided_mean'] == ab and
                srow['bb_provided_mean'] == bb):
            errors.append(f"{fname}: stats_check_df provided means don't match folder {folder}")
            continue

        target_dir = os.path.join(DEST_BASE_DIR, folder)
        if not os.path.isdir(target_dir):
            errors.append(f"{fname}: target folder {target_dir} does not exist")
            continue

        manifest_rows.append({
            "file": fname, "row_idx": row_idx, "folder": folder,
            "src": os.path.join(SOURCE_DIR, fname),
            "dst": os.path.join(target_dir, fname),
        })

    # ---- finish_cells_<row_idx>.csv files ----
    all_finish = sorted(f for f in os.listdir(SOURCE_DIR) if FINISH_RE.match(f))
    for fname in all_finish:
        row_idx = int(FINISH_RE.match(fname).group(1))
        if row_idx >= len(hetero_df):
            errors.append(f"{fname}: row_idx {row_idx} out of range")
            continue
        try:
            inner = pd.read_csv(os.path.join(SOURCE_DIR, fname))
            if int(inner.loc[0, 'row_idx']) != row_idx:
                errors.append(
                    f"{fname}: internal row_idx {inner.loc[0, 'row_idx']} "
                    f"!= filename row_idx {row_idx}"
                )
                continue
        except Exception as e:
            errors.append(f"{fname}: could not read file ({e})")
            continue

        folder, _ = folder_for_row(row_idx, combs)
        target_dir = os.path.join(DEST_BASE_DIR, folder)
        if not os.path.isdir(target_dir):
            errors.append(f"{fname}: target folder {target_dir} does not exist")
            continue

        manifest_rows.append({
            "file": fname, "row_idx": row_idx, "folder": folder,
            "src": os.path.join(SOURCE_DIR, fname),
            "dst": os.path.join(target_dir, fname),
        })

    # ---- write manifest + error log ----
    with open(MANIFEST_PATH, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=["file", "row_idx", "folder", "src", "dst"])
        writer.writeheader()
        writer.writerows(manifest_rows)

    with open(LOG_PATH, 'w') as f:
        f.write('\n'.join(errors))

    print(f"\nMatched {len(manifest_rows)} files (vtk + finish_cells).")
    print(f"{len(errors)} files could not be confidently matched -> see {LOG_PATH}")
    print(f"Manifest written to {MANIFEST_PATH}")

    if DRY_RUN:
        print("\nDRY_RUN is True — nothing was moved.")
        print("Review the manifest and log, then set DRY_RUN = False and rerun to execute.")
        return

    print(f"\nExecuting {ACTION} for {len(manifest_rows)} files...")
    op = shutil.move if ACTION == "move" else shutil.copy2
    moved = 0
    exec_errors = []
    for row in manifest_rows:
        try:
            op(row["src"], row["dst"])
            moved += 1
        except Exception as e:
            exec_errors.append(f"{row['file']}: {ACTION} failed ({e})")
    print(f"Done. {moved}/{len(manifest_rows)} files {ACTION}d.")
    if exec_errors:
        with open(LOG_PATH, 'a') as f:
            f.write('\n' + '\n'.join(exec_errors))
        print(f"{len(exec_errors)} {ACTION} failures appended to {LOG_PATH}")


if __name__ == "__main__":
    main()
