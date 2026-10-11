"""
Lista los combos del batch HOMOGENEO que aun no tienen su CSV final completo.

Uso:
    python pending_homo_tasks.py parents
    python pending_homo_tasks.py children

stdout: indices pendientes como rangos para sbatch (ej. "3,17-20,42");
        vacio si no falta nada.
stderr: resumen legible (completos / pendientes).
"""

import contextlib
import io
import os
import sys

import pandas as pd

# adhvalues imprime los 125 combos al importarse; se silencia.
with contextlib.redirect_stdout(io.StringIO()):
    from adhvalues import combs
from cc3d_homo_config import BASE_OUTPUT_DIR, REPLICATES_PER_COMBO, ROLES

# DEBE coincidir con combo_dir() de homo_morphospace_array.py
COMBO_FOLDER_TEMPLATE = "heritability_5x5x5_{}_{}_{}"


def combo_is_done(jaa, jab, jbb, finish_csv_name):
    """True si existe el CSV final con REPLICATES_PER_COMBO filas."""
    csv_path = os.path.join(
        BASE_OUTPUT_DIR, COMBO_FOLDER_TEMPLATE.format(jaa, jab, jbb),
        finish_csv_name)
    if not os.path.isfile(csv_path):
        return False
    try:
        return len(pd.read_csv(csv_path)) == REPLICATES_PER_COMBO
    except Exception:
        return False


def to_ranges(indices):
    """[0, 1, 2, 5, 7, 8] -> '0-2,5,7-8'"""
    ranges = []
    start = prev = None
    for i in indices:
        if start is None:
            start = prev = i
        elif i == prev + 1:
            prev = i
        else:
            ranges.append((start, prev))
            start = prev = i
    if start is not None:
        ranges.append((start, prev))
    return ",".join(str(a) if a == b else f"{a}-{b}" for a, b in ranges)


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ROLES:
        raise SystemExit(f"Uso: python pending_homo_tasks.py <{'|'.join(ROLES)}>")
    role = sys.argv[1]
    finish_csv_name = ROLES[role]["finish_csv"]

    pending = [i for i, (jaa, jab, jbb) in enumerate(combs)
               if not combo_is_done(jaa, jab, jbb, finish_csv_name)]

    total = len(combs)
    print(f"{role}: {total - len(pending)}/{total} completos, "
          f"{len(pending)} pendientes", file=sys.stderr)
    print(to_ranges(pending))
