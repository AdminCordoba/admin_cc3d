"""
Configuracion para los benchmarks de rendimiento en el cluster.

Estos benchmarks son experimentos aparte del batch real: escriben sus
resultados en su propia carpeta y usan una sola fila representativa de
hetero_adh_df, no las 1250. La idea es correrlos UNA vez para decidir
num_processors y la concurrencia (%K) del array real, no repetirlos cada vez.
"""

import os

from cc3d_config import SCRIPT_DIR, ADH_VALUES_CSV, PIF_TEMPLATE, NUM_CORES  # noqa: F401

# ---------------------------------------------------------------------------
# Benchmark A: num_processors (nucleos por simulacion)
# ---------------------------------------------------------------------------
# Confirmado via `scontrol show node n00X` (sin necesidad de entrar a cada
# nodo): CoresPerSocket=8, ThreadsPerCore=2 -> 16 CPUs logicas por nodo
# (8 nucleos fisicos + hyperthreading). No tiene caso probar mas de 16:
# Slurm ya no te va a dar mas hilos que esos. Vale la pena incluir 16 para
# ver si el hyperthreading realmente ayuda a esta simulacion o si, como es
# comun en codigos ligados a memoria/cache, 8 (nucleos fisicos reales) ya
# es el techo util y de ahi para arriba solo se reparte el mismo trabajo
# entre hilos logicos sin ganar tiempo.
CANDIDATE_NUM_PROCESSORS = [4, 8, 12, 16, 20, 24]
REPEATS_PER_CANDIDATE = 3

# Reducido respecto a NUM_STEPS (30500) para que el benchmark tome minutos
# y no horas. 3000 pasos ya cubre mas de un ciclo completo del steppable de
# temperatura (explicit_cycles_annealing sube/baja cada 5000 pasos), asi que
# el comportamiento computacional por paso es representativo. Si quieres el
# numero exacto de horas que tomaria el batch real, pon esto en el mismo
# valor que NUM_STEPS (tardara proporcionalmente mas).
BENCHMARK_NUM_STEPS = 3000

# ---------------------------------------------------------------------------
# Benchmark B: concurrencia (%K del array)
# ---------------------------------------------------------------------------
# num_processors fijo = NUM_CORES (el valor de produccion, 8), para medir
# el efecto de la concurrencia por si sola, no una mezcla de ambas cosas.
#
# Con 8 cpus-per-task y 16 CPUs logicas por nodo, %6 (2 tareas/nodo, lo que
# ya usabas) es el maximo SIN sobre-suscribir el nodo. Para probar %9 o %12
# (3-4 tareas/nodo) habria que bajar --cpus-per-task en el .slurm (a 5 o 4)
# y en CONCURRENCY_NUM_PROCESSORS aqui abajo -- primero corre Benchmark A
# para saber si bajar nucleos por simulacion sale a cuenta.
CONCURRENCY_NUM_PROCESSORS = NUM_CORES
CONCURRENCY_NUM_STEPS = BENCHMARK_NUM_STEPS

# ---------------------------------------------------------------------------
# Comunes
# ---------------------------------------------------------------------------
BENCHMARK_ROW_IDX = 0  # usa la primera fila de hetero_adh_df.csv como caso representativo
BENCHMARK_OUTPUT_DIR = "/scratch/jessicac/benchmarks"
