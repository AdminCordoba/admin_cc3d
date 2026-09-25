"""
Compara los RUN_TAG generados por benchmark_single_task.py (uno por cada
nivel de concurrencia probado) y muestra, para cada uno:
  - tiempo promedio por simulacion individual (seconds)
  - tiempo TOTAL de pared del lote (end_wall mas tardio - start_wall mas
    temprano), que es lo que realmente te dice si mas concurrencia ayuda
    o si las tareas empiezan a estorbarse entre si.

Uso:
    python analyze_concurrency_benchmark.py k6 k9 k12
"""

import glob
import os
import sys

import pandas as pd

from benchmark_config import BENCHMARK_OUTPUT_DIR

if __name__ == "__main__":
    run_tags = sys.argv[1:]
    if not run_tags:
        raise SystemExit("Uso: python analyze_concurrency_benchmark.py <run_tag_1> [run_tag_2] ...")

    rows = []
    for tag in run_tags:
        tag_dir = os.path.join(BENCHMARK_OUTPUT_DIR, "concurrency", tag)
        csv_files = glob.glob(os.path.join(tag_dir, "timing_task*.csv"))
        if not csv_files:
            print(f"[{tag}] no se encontraron resultados en {tag_dir}, se omite.")
            continue

        df = pd.concat([pd.read_csv(f) for f in csv_files], ignore_index=True)
        rows.append({
            "run_tag": tag,
            "n_tasks": len(df),
            "mean_seconds_per_sim": df["seconds"].mean(),
            "std_seconds_per_sim": df["seconds"].std(),
            "batch_wall_seconds": df["end_wall"].max() - df["start_wall"].min(),
        })

    summary = pd.DataFrame(rows).sort_values("n_tasks")
    print(summary.to_string(index=False))
    print(
        "\nSi 'mean_seconds_per_sim' sube notoriamente al aumentar n_tasks, "
        "esa concurrencia esta saturando el nodo (CPU, memoria o I/O). "
        "El mejor %K es el mas alto donde 'batch_wall_seconds' sigue bajando "
        "sin que 'mean_seconds_per_sim' se dispare."
    )
