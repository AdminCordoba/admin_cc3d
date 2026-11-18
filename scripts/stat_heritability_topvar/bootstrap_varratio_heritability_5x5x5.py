"""
Bootstrap de la diferencia de log-razones de varianzas (heritability 5x5x5) sobre
resúmenes escalares de los diagramas de persistencia (birth-death).

  python bootstrap_varratio_heritability_5x5x5.py [--n-boot B] [--workers W] [--max-tests N]

Pregunta: ¿la variabilidad morfológica entre hijos (f = child), relativa a la
variabilidad entre padres (p = parent), es mayor en el morfoespacio heterogéneo (he)
que en el homogéneo (ho)?

    theta = log(Var(f|he) / Var(p|he)) - log(Var(f|ho) / Var(p|ho))
    H0: theta <= 0      H1: theta > 0      (unilateral, alpha = ALPHA)

RESUMEN POR INDIVIDUO (una unidad = un diagrama de persistencia por celltype y dimensión):
  - dim0: persistencia MEDIA de las componentes finitas = mean(death - birth), sin la
          componente infinita. Es el espaciado típico entre células (aristas del árbol
          de expansión mínima); al promediar no depende del número de células.
  - dim1: persistencia TOTAL de los ciclos = sum(death - birth) (área bajo la curva de
          Betti1). Una unidad sin ciclos vale 0.

TESTS: uno por (adh_comb, celltype, dimension, morphospace_replicate). Cada replicado
hetero (100 hijos, 100 padres) se compara con el homo de su adh_comb (100 y 100); los
replicados no se juntan porque cada uno se construyó con adhesividades distintas.
Los 4 grupos son muestras independientes (padres e hijos se simularon por separado), así
que cada uno se remuestrea por separado, con reemplazo y con su propio n.

MÉTODO (bootstrap-t / studentizado, N_BOOT réplicas):
  t* = (theta* - theta_hat) / se*,  se² = sum_g Var(log s²_g) por el método delta,
      Var(log s²) ~ (m4/m2² - (n-3)/(n-1)) / n      (no asume normalidad)
  - Límite inferior del IC unilateral (1-alpha): theta_hat - q_{1-alpha}(t*) * se_hat
  - p-valor unilateral (calibrado en la frontera de H0, theta = 0):
        p = (1 + #{t* >= theta_hat / se_hat}) / (B + 1)
  IC_inferior > 0  <=>  p < alpha (salvo el +1 del p-valor).
  Se guarda también el límite inferior percentil (cuantil alpha de theta*) como referencia.

CORRECCIÓN MÚLTIPLE: Benjamini-Hochberg dentro de cada adh_comb (familia = 10 replicados
x 3 celltypes x 2 dimensiones = 60 tests).

Salidas:
  SUMMARY_PARQUET  resumen por individuo (trazabilidad)
  RESULTS_CSV      una fila por test
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

# ----------------------------------------------------------------------
# CONFIG
# ----------------------------------------------------------------------
BASE_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_heritability/5x5x5")
BIRTH_DEATH_PARQUET = BASE_DIR / "heritability_5x5x5_birthdeath_rips.parquet"
SUMMARY_PARQUET = BASE_DIR / "persistence_summaries_heritability_5x5x5.parquet"
OUT_DIR = Path("/home/adminc/Documents/admin_cc3d/Figures/stats/7_heritability_topo_bd/"
               "5x5x5/bootstrap_varratio")
RESULTS_CSV = OUT_DIR / "bootstrap_varratio_summaries.csv"

N_BOOT = 100_000
BOOT_CHUNK = 10_000             # réplicas por bloque (limita memoria)
ALPHA = 0.05
SEED = 42
MAX_DEGENERATE_FRAC = 0.05      # máx. fracción de réplicas con alguna varianza 0
N_WORKERS = 16
BATCH_ROWS = 2_000_000

UNIT_COLS = ["adh_comb", "morphospace_type", "morphospace_replicate", "sim_id",
             "individual_id", "cohort", "celltype"]
SUMMARY_NAME = {0: "mean_persistence", 1: "total_persistence"}
EXPECTED_N = 100                # individuos por cohorte en cada replicado / homo

HE, HO = "hetero", "homo"
F, P = "child", "parent"
CELLS = [(HE, F), (HE, P), (HO, F), (HO, P)]          # orden fijo de los 4 grupos
SIGNS = np.array([+1.0, -1.0, -1.0, +1.0])          # theta = he_f - he_p - ho_f + ho_p (en log)
CELL_NAMES = ["he_f", "he_p", "ho_f", "ho_p"]
TEST_KEYS = ["adh_comb", "celltype", "dimension", "morphospace_replicate"]


# ----------------------------------------------------------------------
# 1. RESUMEN POR INDIVIDUO (lectura por bloques)
# ----------------------------------------------------------------------
def compute_summaries() -> pd.DataFrame:
    t0 = time.time()
    pf = pq.ParquetFile(BIRTH_DEATH_PARQUET)
    parts, n_rows, n_inf = [], 0, 0
    for batch in pf.iter_batches(batch_size=BATCH_ROWS,
                                 columns=["dimension", "birth", "death"] + UNIT_COLS):
        df = batch.to_pandas()
        n_rows += len(df)
        for c in UNIT_COLS:
            df[c] = df[c].astype(object).fillna("").astype(str)   # homo: replicado ''
        finite = np.isfinite(df["death"].to_numpy())
        n_inf += int((~finite).sum())
        df = df[finite]
        df = df.assign(pers=df["death"] - df["birth"])
        parts.append(df.groupby(UNIT_COLS + ["dimension"], sort=False)["pers"]
                     .agg(["sum", "count"]))
    # una unidad puede estar partida entre bloques: sum y count son aditivos
    agg = pd.concat(parts).groupby(level=list(range(len(UNIT_COLS) + 1))).sum()

    # todas las unidades x dimensión (dim1 sin ciclos -> suma 0, count 0)
    units = agg.index.droplevel("dimension").unique()
    full = pd.MultiIndex.from_tuples([u + (d,) for u in units for d in SUMMARY_NAME],
                                     names=UNIT_COLS + ["dimension"])
    agg = agg.reindex(full, fill_value=0).reset_index()
    if (agg.loc[agg["dimension"] == 0, "count"] == 0).any():
        raise ValueError("Hay unidades sin componentes finitas en dim0")

    agg["value"] = np.where(agg["dimension"] == 0, agg["sum"] / agg["count"].clip(lower=1),
                            agg["sum"])
    agg["summary"] = agg["dimension"].map(SUMMARY_NAME)
    agg = agg.rename(columns={"count": "n_features"}).drop(columns="sum")
    print(f"birth-death: {n_rows:,} filas ({n_inf:,} deaths infinitos excluidos) -> "
          f"{len(units):,} unidades ({time.time() - t0:.0f} s)")
    print(f"Unidades dim1 sin ciclos: {int(((agg.dimension == 1) & (agg.n_features == 0)).sum()):,}")
    return agg


def build_tasks(summ: pd.DataFrame) -> list:
    """(clave_test, {cell: valores}) para cada replicado hetero x celltype x dimensión."""
    tasks, bad = [], []
    for (adh, ct, dim), g in summ.groupby(["adh_comb", "celltype", "dimension"], sort=True):
        ho = {(HO, c): gc["value"].to_numpy(np.float64)
              for c, gc in g[g["morphospace_type"] == HO].groupby("cohort")}
        he = g[g["morphospace_type"] == HE]
        for rep, gr in he.groupby("morphospace_replicate", sort=True):
            cells = {**{(HE, c): gc["value"].to_numpy(np.float64)
                        for c, gc in gr.groupby("cohort")}, **ho}
            sizes = [len(cells.get(cell, [])) for cell in CELLS]
            if sizes != [EXPECTED_N] * 4:
                bad.append(((adh, ct, dim, rep), sizes))
            tasks.append(((adh, ct, dim, rep), cells))
    print(f"Tests: {len(tasks):,} | con n distinto de {EXPECTED_N}: {len(bad)}")
    for b in bad[:10]:
        print("  ", b)
    return tasks


# ----------------------------------------------------------------------
# 2. BOOTSTRAP
# ----------------------------------------------------------------------
def log_var_and_delta(x: np.ndarray):
    """x (..., n): log s² (ddof=1) y Var(log s²) por el método delta, por fila."""
    n = x.shape[-1]
    d = x - x.mean(axis=-1, keepdims=True)
    d2 = d * d
    m2 = d2.mean(axis=-1)
    m4 = (d2 * d2).mean(axis=-1)
    m2 = np.where(m2 > 1e-300, m2, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log(m2 * n / (n - 1)), (m4 / m2**2 - (n - 3) / (n - 1)) / n


def run_test(task, n_boot: int = N_BOOT, index: int = 0) -> dict:
    key, cells = task
    out = dict(zip(TEST_KEYS, key))
    if any(len(cells.get(cell, [])) < 3 for cell in CELLS):
        out["status"] = "missing_cell"
        return out

    rng = np.random.default_rng([SEED, index])
    log_obs, var_obs = np.empty(4), np.empty(4)
    for i, cell in enumerate(CELLS):
        x = cells[cell]
        log_obs[i], var_obs[i] = log_var_and_delta(x)
        out[f"n_{CELL_NAMES[i]}"] = len(x)
        out[f"mean_{CELL_NAMES[i]}"] = float(x.mean())
        out[f"var_{CELL_NAMES[i]}"] = float(np.var(x, ddof=1))
    out["ratio_he"] = out["var_he_f"] / out["var_he_p"] if out["var_he_p"] > 0 else np.nan
    out["ratio_ho"] = out["var_ho_f"] / out["var_ho_p"] if out["var_ho_p"] > 0 else np.nan
    if not np.all(np.isfinite(log_obs)):
        out["status"] = "zero_var"
        return out

    theta_hat = float(SIGNS @ log_obs)
    se_hat = float(np.sqrt(var_obs.sum()))
    t_obs = theta_hat / se_hat

    theta_b, t_b = [], []
    for start in range(0, n_boot, BOOT_CHUNK):
        b = min(BOOT_CHUNK, n_boot - start)
        lg, vr = np.empty((4, b)), np.empty((4, b))
        for i, cell in enumerate(CELLS):
            x = cells[cell]
            lg[i], vr[i] = log_var_and_delta(x[rng.integers(0, len(x), size=(b, len(x)))])
        ok = np.all(np.isfinite(lg), axis=0)
        th = SIGNS @ lg[:, ok]
        theta_b.append(th)
        t_b.append((th - theta_hat) / np.sqrt(vr[:, ok].sum(axis=0)))
    theta_b, t_b = np.concatenate(theta_b), np.concatenate(t_b)

    out.update(theta_hat=theta_hat, se_hat=se_hat, t_obs=t_obs, n_boot_valid=len(t_b))
    if 1 - len(t_b) / n_boot > MAX_DEGENERATE_FRAC:
        out["status"] = "degenerate"
        return out
    out.update(
        ci_lower=theta_hat - np.quantile(t_b, 1 - ALPHA) * se_hat,
        ci_lower_percentile=float(np.quantile(theta_b, ALPHA)),
        p_value=(1 + int(np.sum(t_b >= t_obs))) / (len(t_b) + 1),
        status="ok",
    )
    return out


def _run_chunk(args):
    chunk, start, n_boot = args
    return [run_test(t, n_boot=n_boot, index=start + j) for j, t in enumerate(chunk)]


def bh_adjust(p: np.ndarray) -> np.ndarray:
    n = len(p)
    order = np.argsort(p)
    adj = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(adj, 1.0)
    return out


# ----------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------
def arg(name, default, cast=str):
    return cast(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


if __name__ == "__main__":
    n_boot = arg("--n-boot", N_BOOT, int)
    workers = arg("--workers", N_WORKERS, int)
    max_tests = arg("--max-tests", 0, int)

    t0 = time.time()
    summ = compute_summaries()
    summ.to_parquet(SUMMARY_PARQUET, index=False)
    print(f"Guardado: {SUMMARY_PARQUET}")
    print("\nResumen por dimensión x tipo x cohorte (media / sd entre individuos):")
    print(summ.groupby(["dimension", "morphospace_type", "cohort"])
          ["value"].agg(["mean", "std"]).round(3).to_string())

    tasks = build_tasks(summ)
    del summ
    if max_tests:
        tasks = tasks[:max_tests]
    print(f"\nB = {n_boot:,} | workers: {workers}")

    chunk_size = 20
    jobs = [(tasks[s:s + chunk_size], s, n_boot) for s in range(0, len(tasks), chunk_size)]
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for i, res in enumerate(ex.map(_run_chunk, jobs), start=1):
            rows.extend(res)
            if i % 25 == 0 or i == len(jobs):
                print(f"  {len(rows):>6,}/{len(tasks):,} tests | {time.time() - t0:5.0f} s",
                      flush=True)

    res = pd.DataFrame(rows)
    res["summary"] = res["dimension"].map(SUMMARY_NAME)
    res["p_adj_bh"] = np.nan
    ok = res["status"].eq("ok")
    for adh, idx in res[ok].groupby("adh_comb").groups.items():     # familia = adh_comb
        res.loc[idx, "p_adj_bh"] = bh_adjust(res.loc[idx, "p_value"].to_numpy())
    res["reject_h0"] = res["ci_lower"] > 0
    res["reject_h0_bh"] = res["p_adj_bh"] < ALPHA
    res["n_boot"], res["alpha"] = n_boot, ALPHA

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_csv = RESULTS_CSV.with_name(RESULTS_CSV.stem + ("_TEST" if max_tests else "") + ".csv")
    res.to_csv(out_csv, index=False)

    print(f"\nEstado de los tests:\n{res['status'].value_counts().to_string()}")
    s = res[ok]
    print(f"\nTestados: {len(s):,} | IC inferior > 0: {int(s['reject_h0'].sum()):,} "
          f"({s['reject_h0'].mean():.1%}) | BH(adh_comb) < {ALPHA}: "
          f"{int(s['reject_h0_bh'].sum()):,} ({s['reject_h0_bh'].mean():.1%})")
    print("\nPor dimensión x celltype:")
    print(s.groupby(["dimension", "celltype"]).agg(
        theta_mediana=("theta_hat", "median"), frac_theta_pos=("theta_hat", lambda x: (x > 0).mean()),
        ic_inf_pos=("reject_h0", "mean"), bh_signif=("reject_h0_bh", "mean")).round(3).to_string())
    print(f"\nGuardado: {out_csv} ({time.time() - t0:.0f} s)")
