"""
Benchmark A — cuantos nucleos por simulacion (num_processors) tiene sentido.

Corre, en UN solo nodo, la misma simulacion representativa con cada valor
de CANDIDATE_NUM_PROCESSORS (benchmark_config.py), REPEATS_PER_CANDIDATE
veces cada uno, y guarda segundos/simulacion en un CSV.

No es un job array: es un solo job que pide de una vez el maximo de
nucleos que se va a probar (--cpus-per-task = max(CANDIDATE_NUM_PROCESSORS)
en el .slurm) y adentro va variando cuantos le pasa a CC3D.

Lo que buscas en el resultado: si el tiempo por simulacion sigue bajando
claramente al subir num_processors, hay margen para subirlo en produccion.
Si se aplana (o empeora) despues de cierto valor, mejor quedarte ahi y usar
los nucleos sobrantes del nodo para mas concurrencia (Benchmark B).
"""

import os

import pandas as pd

from cc3d_config import ADH_VALUES_CSV
from benchmark_config import (
    CANDIDATE_NUM_PROCESSORS, REPEATS_PER_CANDIDATE, BENCHMARK_NUM_STEPS,
    BENCHMARK_ROW_IDX, BENCHMARK_OUTPUT_DIR,
)
from benchmark_sim import run_timed_sim

if __name__ == "__main__":
    os.makedirs(BENCHMARK_OUTPUT_DIR, exist_ok=True)

    hetero_adh_df = pd.read_csv(ADH_VALUES_CSV)
    row = hetero_adh_df.iloc[BENCHMARK_ROW_IDX]

    results = []
    for num_processors in CANDIDATE_NUM_PROCESSORS:
        for repeat in range(REPEATS_PER_CANDIDATE):
            tag = f"nproc{num_processors}_r{repeat}"
            print(f"Corriendo {tag} ({BENCHMARK_NUM_STEPS} pasos)...", flush=True)
            elapsed = run_timed_sim(
                row, num_processors, BENCHMARK_NUM_STEPS, BENCHMARK_OUTPUT_DIR, tag)
            print(f"  -> {elapsed:.1f} s", flush=True)
            results.append({
                "num_processors": num_processors,
                "repeat": repeat,
                "seconds": elapsed,
            })

    df = pd.DataFrame(results)
    out_csv = os.path.join(BENCHMARK_OUTPUT_DIR, "benchmark_num_processors.csv")
    df.to_csv(out_csv, index=False)

    summary = df.groupby("num_processors")["seconds"].agg(["mean", "std"])
    print("\nResumen (segundos por simulacion, promedio +/- desv. std.):")
    print(summary)
    print(f"\nDetalle completo guardado en {out_csv}")
