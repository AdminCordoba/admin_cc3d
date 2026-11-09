"""
Consolidate all finish_cells_*.csv files (one row each) scattered across the
125 samemean_x_y_z subfolders into a single csv, then delete the originals.

Expected source layout:
    <SOURCE_ROOT>/samemean_1_1_1/finish_cells_0.csv
    <SOURCE_ROOT>/samemean_1_1_1/finish_cells_1.csv
    ...
    <SOURCE_ROOT>/samemean_1_1_25/finish_cells_0.csv
    ...

Each finish_cells_N.csv looks like:
    row_idx,Num_finishing_cells
    0,64

Output csv:
    Sim_name,sim_id,Num_finishing_cells
    "[1, 1, 1]",0,64
    "[1, 1, 1]",1,64
    ...
"""

import csv
import re
from pathlib import Path

# ----------------------------- Config ------------------------------------

SOURCE_ROOT = Path("/home/adminc/Documents/admin_cc3d/Output/same_mean_test/5x5x5")
SUBFOLDER_PREFIX = "samemean_"          # samemean_1_1_1 -> subfolder name
FINISH_CELLS_GLOB = "finish_cells_*.csv"

OUTPUT_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/files")
OUTPUT_FILENAME = "samemean_5x5x5_hetero_finish_cells.csv"

DELETE_SOURCES_AFTER_SAVE = True        # set False to keep the originals

# ---------------------------------------------------------------------------


def parse_sim_name(subfolder_name: str) -> str:
    """
    "samemean_1_1_25" -> "[1, 1, 25]"
    """
    suffix = subfolder_name[len(SUBFOLDER_PREFIX):]
    parts = suffix.split("_")
    return "[" + ", ".join(parts) + "]"


def sim_id_from_filename(csv_path: Path) -> int:
    """
    "finish_cells_37.csv" -> 37
    """
    match = re.search(r"finish_cells_(\d+)\.csv$", csv_path.name)
    if not match:
        raise ValueError(f"Could not parse sim_id from filename: {csv_path.name}")
    return int(match.group(1))


def read_num_finishing_cells(csv_path: Path) -> int:
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        row = next(reader)
        return int(row["Num_finishing_cells"])


def main() -> None:
    subfolders = sorted(
        p for p in SOURCE_ROOT.iterdir()
        if p.is_dir() and p.name.startswith(SUBFOLDER_PREFIX)
    )
    if not subfolders:
        raise SystemExit(f"No '{SUBFOLDER_PREFIX}*' subfolders found under {SOURCE_ROOT}")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    output_path = OUTPUT_DIR / OUTPUT_FILENAME

    rows_written = 0
    files_to_delete = []

    with open(output_path, "w", newline="") as out_f:
        writer = csv.writer(out_f)
        writer.writerow(["Sim_name", "sim_id", "Num_finishing_cells"])

        for subfolder in subfolders:
            sim_name = parse_sim_name(subfolder.name)
            source_files = sorted(
                subfolder.glob(FINISH_CELLS_GLOB),
                key=sim_id_from_filename,
            )

            if not source_files:
                print(f"  [warn] no finish_cells files found in {subfolder}")
                continue

            for csv_path in source_files:
                sim_id = sim_id_from_filename(csv_path)
                num_finishing_cells = read_num_finishing_cells(csv_path)
                writer.writerow([sim_name, sim_id, num_finishing_cells])
                rows_written += 1
                files_to_delete.append(csv_path)

    print(f"Wrote {rows_written} rows from {len(subfolders)} subfolders to:")
    print(f"  {output_path}")

    if DELETE_SOURCES_AFTER_SAVE:
        for csv_path in files_to_delete:
            csv_path.unlink()
        print(f"Deleted {len(files_to_delete)} source finish_cells files.")
    else:
        print("DELETE_SOURCES_AFTER_SAVE is False -- source files were kept.")


if __name__ == "__main__":
    main()
