"""
Curvas de Betti a partir del parquet de birth-death de heritability 5x5x5.

  python compute_betti_from_birthdeath_heritability_5x5x5.py [--batch-rows N] [--max-mb M]

Versión heritability de stat_samemean_topvar/compute_betti_from_birthdeath_samemean_5x5x5.py,
sin el diagnóstico de radios (histogramas): sólo resume r_max_death y calcula Betti.

BAJO CONSUMO DE MEMORIA (el parquet tiene ~50M filas; cargarlo entero no cabe en RAM):
  el parquet se lee por bloques de BATCH_ROWS filas, en dos pasadas.
  - Pasada 1: sólo dimension, death, adh_comb, celltype -> r_max_death por grupo
    (máximo acumulado bloque a bloque; en memoria sólo queda una tabla de ~750 grupos).
  - Pasada 2: con el grid de cada grupo ya fijo, la curva de Betti de cada unidad sólo
    depende de sus propias filas, así que se calcula bloque a bloque y se escribe al
    parquet de salida. La última unidad de cada bloque (que puede seguir en el bloque
    siguiente) se arrastra al siguiente bloque.
  - Si la memoria del proceso supera MAX_RSS_MB, el script se detiene solo.

Pasos:
  1. Para cada grupo = (adh_comb, celltype, dimension), que contiene las sims homo y hetero,
     parent y child, de esa combinación (~2200 unidades), se calcula r_max_death: el máximo
     death finito del grupo
  2. Un grid de radios por grupo: 0, RADIUS_STEP, 2*RADIUS_STEP, ... hasta cubrir su
     r_max_death (el último radio es el primer múltiplo de RADIUS_STEP >= r_max_death).
     Todos los grupos comparten el mismo paso y origen; homo/hetero y parent/child comparten
     el grid dentro del grupo para poder compararse radio a radio
  3. Curva de Betti por (unidad, dimension), evaluada en el grid de SU grupo; la columna
     r_max_death indica el radio máximo de muerte de cada grupo; vale NA en los grupos sin
     ningún feature con death finito
  4. Guarda BETTI_PARQUET (parquet en vez de CSV por tamaño: decenas de millones de filas),
     ordenado por unidad (no por grupo)

Unidad de análisis = un archivo de persistencia =
  (adh_comb, morphospace_type, morphospace_replicate, sim_id, individual_id, cohort, celltype)
  (morphospace_replicate es nulo en homo). Las filas de cada archivo están contiguas en el
  parquet de entrada, así que la unidad se identifica por los cambios de metadatos entre
  filas consecutivas; se verifica que ninguna unidad aparezca en dos bloques distintos.
"""
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

# ----------------------------------------------------------------------
# CONFIG: rutas
# ----------------------------------------------------------------------
BASE_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_heritability/5x5x5")
BIRTH_DEATH_PARQUET = BASE_DIR / "heritability_5x5x5_birthdeath_rips.parquet"
BETTI_PARQUET = BASE_DIR / "bettifrombd_05radii_rmax.parquet"

# ----------------------------------------------------------------------
# CONFIG: columnas y estructura esperada
# ----------------------------------------------------------------------
UNIT_COLS = ["adh_comb", "morphospace_type", "morphospace_replicate", "sim_id",
             "individual_id", "cohort", "celltype"]
GROUP_COLS = ["adh_comb", "celltype", "dimension"]  # un grid de radios por grupo
DIMENSIONS = [0, 1]
# unidades por (adh_comb, morphospace_type, cohort, celltype)
EXPECTED_UNITS = {"hetero": 1000, "homo": 100}

# ----------------------------------------------------------------------
# CONFIG: grid de radios y memoria
# ----------------------------------------------------------------------
RADIUS_STEP = 0.5            # paso del grid: 0, 0.5, 1, 1.5, ... hasta cubrir r_max_death del grupo
R_MAX_COL = "r_max_death"    # columna con el radio máximo de muerte de cada grupo
N_WORST_GROUPS_REPORTED = 10
BATCH_ROWS = 1_000_000       # filas de birth-death leídas por bloque
MAX_RSS_MB = 3000            # límite de seguridad de memoria del proceso


def rss_mb() -> float:
    """Memoria residente actual del proceso (MB)."""
    with open("/proc/self/statm") as f:
        return int(f.read().split()[1]) * 4096 / 1e6


def check_memory(max_mb: float) -> float:
    mem = rss_mb()
    if mem > max_mb:
        raise MemoryError(f"Memoria del proceso ({mem:.0f} MB) superó el límite de {max_mb} MB")
    return mem


# ----------------------------------------------------------------------
# PASADA 1: RADIO MÁXIMO DE MUERTE POR GRUPO (adh_comb x celltype x dimension)
# ----------------------------------------------------------------------
def compute_group_radii(batch_rows: int, max_mb: float) -> pd.DataFrame:
    """Una fila por grupo (adh_comb, celltype, dimension) con:
      R_MAX_COL   máximo death finito del grupo; NaN si el grupo no tiene ningún
                  feature con death finito
      n_radii     nº de radios del grid; en grupos sin features el grid llega hasta la
                  mediana de R_MAX_COL de su dimensión (sólo para escribir Betti = 0)
    """
    t0 = time.time()
    pf = pq.ParquetFile(BIRTH_DEATH_PARQUET)
    r_max = {}            # (adh, ct, dim) -> max death finito
    adh_ct = set()        # combinaciones (adh, ct) presentes
    n_rows, n_inf, dims_seen = 0, 0, set()
    for batch in pf.iter_batches(batch_size=batch_rows,
                                 columns=["dimension", "death", "adh_comb", "celltype"]):
        df = batch.to_pandas()
        n_rows += len(df)
        finite = np.isfinite(df["death"].to_numpy())
        n_inf += int((~finite).sum())
        dims_seen.update(df["dimension"].unique().tolist())
        adh_ct.update(df[["adh_comb", "celltype"]].astype(str).drop_duplicates()
                      .itertuples(index=False, name=None))
        mx = (df[finite].groupby(["adh_comb", "celltype", "dimension"], observed=True)["death"].max())
        for k, v in mx.items():
            k = (str(k[0]), str(k[1]), int(k[2]))
            r_max[k] = max(v, r_max.get(k, -np.inf))
        del df
        check_memory(max_mb)

    print(f"birth_death: {n_rows:,} filas ({time.time() - t0:.0f} s)")
    print(f"  dimensiones: {sorted(dims_seen)}")
    print(f"  adh_comb x celltype: {len(adh_ct)}")
    print(f"  deaths infinitos: {n_inf}")
    if sorted(dims_seen) != DIMENSIONS:
        raise ValueError(f"Dimensiones inesperadas: {sorted(dims_seen)} (esperadas {DIMENSIONS})")

    table = pd.DataFrame([(a, c, d) for a, c in sorted(adh_ct) for d in DIMENSIONS],
                         columns=GROUP_COLS)
    table[R_MAX_COL] = [r_max.get(k, np.nan) for k in table[GROUP_COLS].itertuples(index=False, name=None)]
    fallback = table.groupby("dimension")[R_MAX_COL].median()
    r_grid_max = table[R_MAX_COL].fillna(table["dimension"].map(fallback))
    table["n_radii"] = np.ceil(r_grid_max / RADIUS_STEP).astype(int) + 1

    n_na = int(table[R_MAX_COL].isna().sum())
    if n_na:
        print(f"\nWARNING: {n_na} grupo(s) sin features con death finito: {R_MAX_COL} = NA, "
              f"Betti = 0 en un grid de relleno (hasta la mediana de {R_MAX_COL} de su dimensión):")
        print(table.loc[table[R_MAX_COL].isna(), GROUP_COLS].head(20).to_string(index=False))
    return table


def print_group_summary(table: pd.DataFrame) -> None:
    print(f"\n{'=' * 70}\n=== Radio máximo de muerte ({R_MAX_COL}) por grupo "
          f"(adh_comb x celltype x dimensión) ===\n{'=' * 70}")
    print(f"grupos: {len(table)} (sin features, {R_MAX_COL} = NA: {int(table[R_MAX_COL].isna().sum())})")
    print(f"\nDistribución de {R_MAX_COL} entre grupos, por dimensión x celltype:")
    print(table.groupby(["dimension", "celltype"])[R_MAX_COL].describe()
          [["min", "25%", "50%", "75%", "max"]].round(4).to_string())
    print(f"\nNº de radios del grid por grupo, por dimensión x celltype:")
    print(table.groupby(["dimension", "celltype"])["n_radii"].describe()
          [["min", "50%", "max"]].to_string())
    print(f"\n{N_WORST_GROUPS_REPORTED} grupos con mayor {R_MAX_COL}:")
    print(table.nlargest(N_WORST_GROUPS_REPORTED, R_MAX_COL)
          [GROUP_COLS + [R_MAX_COL, "n_radii"]].round(4).to_string(index=False))


# ----------------------------------------------------------------------
# PASADA 2: BETTI POR UNIDAD, BLOQUE A BLOQUE
# ----------------------------------------------------------------------
def output_schema() -> pa.Schema:
    dict_str = pa.dictionary(pa.int32(), pa.string())
    return pa.schema([(c, dict_str) for c in UNIT_COLS]
                     + [("dimension", pa.int8()), ("Betti", pa.int32()),
                        ("radius", pa.float64()), (R_MAX_COL, pa.float64())])


def unit_starts(tbl: pa.Table) -> np.ndarray:
    """Posiciones donde empieza una unidad nueva (cambio en algún metadato).
    Requiere diccionarios unificados para que los códigos sean comparables."""
    change = np.zeros(tbl.num_rows, dtype=bool)
    change[0] = True
    for c in UNIT_COLS:
        codes = tbl.column(c).combine_chunks().indices.to_numpy(zero_copy_only=False)
        codes = np.where(pc.is_null(tbl.column(c)).to_numpy(zero_copy_only=False), -1, codes)
        change[1:] |= codes[1:] != codes[:-1]
    return np.flatnonzero(change)


def betti_for_units(tbl: pa.Table, starts: np.ndarray, grid_info: dict, global_grid: np.ndarray):
    """
    Betti(r) = # features con birth <= r < death, por (unidad, dimensión), con el grid de
    radios del grupo (adh_comb, celltype, dimension) de cada unidad. Las combinaciones
    unidad x dimensión sin features se rellenan con Betti = 0 en todos los radios.

    Cada feature está vivo en los radios de índice [i_b, i_d) del grid, con
      i_b = primer i con grid[i] >= birth   (birth <= r)
      i_d = primer i con grid[i] >= death   (r < death; inf -> fuera del grid)
    (searchsorted compara contra los mismos radios, así que es exacto). Se suma +1 en i_b
    y -1 en i_d (recortado al final del bloque de la unidad) y se acumula.
    """
    n_rows = tbl.num_rows
    units = tbl.select(UNIT_COLS).take(pa.array(starts)).to_pandas()
    for c in UNIT_COLS:
        units[c] = units[c].astype(object).where(units[c].notna(), None)  # nulo -> None (no NaN)
    n_units = len(units)
    unit_of_row = np.repeat(np.arange(n_units), np.diff(np.append(starts, n_rows)))

    # bloque de salida de cada (unidad, dimensión): n_radii filas, en orden unidad -> dim
    n_dims = len(DIMENSIONS)
    keys = [(a, c, d) for a, c in zip(units["adh_comb"], units["celltype"]) for d in DIMENSIONS]
    n_radii = np.array([grid_info[k][0] for k in keys], dtype=np.int64)
    r_max = np.array([grid_info[k][1] for k in keys], dtype=np.float64)
    block_start = np.concatenate([[0], np.cumsum(n_radii)])
    total = int(block_start[-1])

    dim = tbl.column("dimension").to_numpy().astype(np.int64)
    birth = tbl.column("birth").to_numpy()
    death = tbl.column("death").to_numpy()
    blk = unit_of_row * n_dims + np.searchsorted(DIMENSIONS, dim)
    n_blk = n_radii[blk]
    i_b = np.minimum(np.searchsorted(global_grid, birth, side="left"), n_blk)
    i_d = np.minimum(np.searchsorted(global_grid, death, side="left"), n_blk)
    alive = i_b < i_d
    s = block_start[blk[alive]]
    diff = (np.bincount(s + i_b[alive], minlength=total + 1)
            - np.bincount(s + i_d[alive], minlength=total + 1))
    betti = np.cumsum(diff[:-1]).astype(np.int32)

    # radio de cada fila de salida = posición dentro de su bloque * paso
    blk_out = np.repeat(np.arange(len(n_radii)), n_radii)
    pos = np.arange(total) - block_start[blk_out]
    unit_out = blk_out // n_dims

    out = {c: pa.array(units[c].to_numpy()[unit_out], type=pa.string()).dictionary_encode()
           for c in UNIT_COLS}
    out["dimension"] = pa.array(np.asarray(DIMENSIONS, dtype=np.int8)[blk_out % n_dims])
    out["Betti"] = pa.array(betti)
    out["radius"] = pa.array(global_grid[pos])
    out[R_MAX_COL] = pa.array(r_max[blk_out], from_pandas=True)
    return pa.table(out, schema=output_schema()), units


def compute_and_save_betti(table: pd.DataFrame, batch_rows: int, max_mb: float) -> Counter:
    t0 = time.time()
    grid_info = {k: (n, r) for k, n, r in zip(table[GROUP_COLS].itertuples(index=False, name=None),
                                               table["n_radii"], table[R_MAX_COL])}
    # grid común: cada grupo usa sus primeros n_radii radios
    global_grid = np.arange(int(table["n_radii"].max())) * RADIUS_STEP

    pf = pq.ParquetFile(BIRTH_DEATH_PARQUET)
    tmp_out = BETTI_PARQUET.with_suffix(".parquet.tmp")
    writer = pq.ParquetWriter(tmp_out, output_schema(), compression="zstd")
    seen_units = set()
    unit_counts = Counter()
    carry = None
    n_in, n_out = 0, 0

    def process(tbl: pa.Table, starts: np.ndarray):
        nonlocal n_out
        out, units = betti_for_units(tbl, starts, grid_info, global_grid)
        writer.write_table(out)
        n_out += out.num_rows
        for u in units.itertuples(index=False, name=None):
            if u in seen_units:
                raise ValueError(f"Unidad repartida en bloques no contiguos del parquet: {u}")
            seen_units.add(u)
        unit_counts.update(units[["adh_comb", "morphospace_type", "cohort", "celltype"]]
                           .itertuples(index=False, name=None))

    try:
        for n_batch, batch in enumerate(pf.iter_batches(batch_size=batch_rows,
                                                        columns=["dimension", "birth", "death"] + UNIT_COLS),
                                        start=1):
            n_in += batch.num_rows
            tbl = pa.Table.from_batches([batch])
            if carry is not None:
                tbl = pa.concat_tables([carry, tbl])
            tbl = tbl.unify_dictionaries().combine_chunks()
            starts = unit_starts(tbl)
            # la última unidad puede continuar en el siguiente bloque: se arrastra
            carry = tbl.slice(starts[-1])
            if len(starts) > 1:
                process(tbl.slice(0, starts[-1]), starts[:-1])
            del tbl
            mem = check_memory(max_mb)
            print(f"  bloque {n_batch:>3}/{pf.num_row_groups} | filas leídas: {n_in:>11,} | "
                  f"filas Betti: {n_out:>12,} | unidades: {len(seen_units):>7,} | "
                  f"RAM: {mem:6.0f} MB | {time.time() - t0:5.0f} s", flush=True)
        if carry is not None and carry.num_rows:
            process(carry, np.array([0]))
    finally:
        writer.close()

    tmp_out.replace(BETTI_PARQUET)
    print(f"\nUnidades: {len(seen_units):,} | filas Betti escritas: {n_out:,} "
          f"({time.time() - t0:.0f} s)")
    print(f"Guardado: {BETTI_PARQUET}")
    return unit_counts


def check_group_sizes(unit_counts: Counter) -> None:
    """Unidades por (adh_comb, morphospace_type, cohort, celltype); cada una tiene
    todas las dimensiones."""
    sizes = pd.Series(unit_counts)
    expected = pd.Series([EXPECTED_UNITS[k[1]] for k in sizes.index], index=sizes.index)
    ok = sizes.eq(expected)
    print(f"Grupos con el nº esperado de sims {EXPECTED_UNITS}: {ok.all()} ({len(sizes)} grupos)")
    if not ok.all():
        print(sizes[~ok].head(20).to_string())


# ----------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------
if __name__ == "__main__":
    batch_rows, max_mb = BATCH_ROWS, MAX_RSS_MB
    if "--batch-rows" in sys.argv:
        batch_rows = int(sys.argv[sys.argv.index("--batch-rows") + 1])
    if "--max-mb" in sys.argv:
        max_mb = float(sys.argv[sys.argv.index("--max-mb") + 1])

    table = compute_group_radii(batch_rows, max_mb)
    print_group_summary(table)
    unit_counts = compute_and_save_betti(table, batch_rows, max_mb)
    check_group_sizes(unit_counts)
