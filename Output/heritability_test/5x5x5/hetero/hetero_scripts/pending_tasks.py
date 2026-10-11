"""
Lista las filas de hetero_adh_df cuya tarea NO ha terminado, en formato
listo para `sbatch --array=`.

Uso:
    python pending_tasks.py parents
    python pending_tasks.py children

Imprime el resumen (completas/pendientes) a stderr y la lista de indices
pendientes a stdout, para poder usarla asi:
    sbatch --array=$(python pending_tasks.py parents)%9 run_cc3d_parents_array.slurm
"""

import sys

import pandas as pd

from cc3d_config import ADH_VALUES_CSV, PARENTS_FINISH_CSV, CHILDREN_FINISH_CSV
from cc3d_paths import row_is_done

FINISH_CSV_BY_MODE = {
    "parents": PARENTS_FINISH_CSV,
    "children": CHILDREN_FINISH_CSV,
}


def compress_ranges(indices):
    """[0, 1, 2, 5, 7, 8] -> '0-2,5,7-8'"""
    if not indices:
        return ""
    ranges = []
    start = prev = indices[0]
    for i in indices[1:]:
        if i == prev + 1:
            prev = i
            continue
        ranges.append((start, prev))
        start = prev = i
    ranges.append((start, prev))
    return ",".join(str(a) if a == b else f"{a}-{b}" for a, b in ranges)


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in FINISH_CSV_BY_MODE:
        raise SystemExit("Uso: python pending_tasks.py parents|children")
    mode = sys.argv[1]
    finish_csv = FINISH_CSV_BY_MODE[mode]

    df = pd.read_csv(ADH_VALUES_CSV)
    pending = [i for i in range(len(df))
               if not row_is_done(df.iloc[i], i, finish_csv)]

    print(f"[{mode}] completas: {len(df) - len(pending)} / {len(df)}"
          f"   pendientes: {len(pending)}", file=sys.stderr)
    print(compress_ranges(pending))


if __name__ == "__main__":
    main()
