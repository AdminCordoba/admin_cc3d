"""
Benchmark B — una tarea de este script = una simulacion representativa,
con num_processors fijo (CONCURRENCY_NUM_PROCESSORS = NUM_CORES de
produccion). El objetivo NO es medir esta simulacion sola, sino compararla
cuando corre en distintos niveles de concurrencia (%K del array).

Uso: se manda el mismo array benchmark_concurrency_array.slurm varias
veces, cambiando --array=0-K-1%K (K tareas, todas simultaneas) y un
RUN_TAG distinto cada vez (para no pisar resultados de la corrida
anterior). Luego analyze_concurrency_benchmark.py compara los RUN_TAG
entre si.

Ejemplo para comparar 6, 9 y 12 tareas simultaneas (ajusta segun lo que
reporte `nproc --all` en n002/n003/n004):
    sbatch --array=0-5%6   benchmark_concurrency_array.slurm k6
    sbatch --array=0-8%9   benchmark_concurrency_array.slurm k9
    sbatch --array=0-11%12 benchmark_concurrency_array.slurm k12
"""

import os
import sys
import time

import pandas as pd

from cc3d_config import ADH_VALUES_CSV
from benchmark_config import (
    CONCURRENCY_NUM_PROCESSORS, CONCURRENCY_NUM_STEPS, BENCHMARK_ROW_IDX,
    BENCHMARK_OUTPUT_DIR,
)
from benchmark_sim import run_timed_sim

if __name__ == "__main__":
    if "SLURM_ARRAY_TASK_ID" in os.environ:
        task_id = int(os.environ["SLURM_ARRAY_TASK_ID"])
    elif len(sys.argv) > 1:
        task_id = int(sys.argv[1])
    else:
        raise SystemExit("No SLURM_ARRAY_TASK_ID ni indice por argumento.")

    run_tag = os.environ.get("RUN_TAG", "default")

    out_dir = os.path.join(BENCHMARK_OUTPUT_DIR, "concurrency", run_tag)
    os.makedirs(out_dir, exist_ok=True)

    hetero_adh_df = pd.read_csv(ADH_VALUES_CSV)
    row = hetero_adh_df.iloc[BENCHMARK_ROW_IDX]

    start_wall = time.time()
    elapsed = run_timed_sim(
        row, CONCURRENCY_NUM_PROCESSORS, CONCURRENCY_NUM_STEPS,
        out_dir, tag=f"task{task_id}")
    end_wall = time.time()

    pd.DataFrame([{
        "run_tag": run_tag,
        "task_id": task_id,
        "hostname": os.uname().nodename,
        "start_wall": start_wall,
        "end_wall": end_wall,
        "seconds": elapsed,
    }]).to_csv(os.path.join(out_dir, f"timing_task{task_id}.csv"), index=False)
