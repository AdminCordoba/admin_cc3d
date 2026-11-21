"""
Bootstrap de la diferencia de log-razones de varianzas (heritability 5x5x5, Betti),
UN TEST POR RADIO del grid de 0.5.

  python bootstrap_varratio_heritability_5x5x5_byradius.py [--hetero-mode replicate|pooled]
                                                           [--n-boot B] [--workers W] [--max-groups N]

Versión "por radio" del análisis (la anterior a los resúmenes escalares de la curva, que
están en bootstrap_varratio_heritability_5x5x5.py).

Pregunta: ¿la variabilidad de los hijos (f = child) relativa a la de los padres
(p = parent) es mayor en el morfoespacio heterogéneo (he) que en el homogéneo (ho)?

    theta = log(Var(f|he) / Var(p|he)) - log(Var(f|ho) / Var(p|ho))
    H0: theta <= 0      H1: theta > 0      (unilateral, alpha = ALPHA)

Un test por grupo (adh_comb, celltype, dimension, radius) [+ morphospace_replicate si
--hetero-mode replicate], sobre los valores de Betti de cada unidad del parquet de
compute_betti_from_birthdeath_heritability_5x5x5.py.

  - replicate : (por defecto) un test por replicado hetero (100 unidades) contra el mismo
                homo (100). Es el modo correcto: cada replicado hetero se construyó con
                valores de adhesividad distintos, así que juntarlos mezclaría la variación
                entre replicados con la variación entre individuos.
  - pooled    : he = las 1000 unidades de los 10 replicados juntas (sólo como referencia).

Método (cada uno de los 4 grupos ho-f, ho-p, he-f, he-p se remuestrea por separado,
con reemplazo y con su propio n):
  1. Varianzas muestrales (denominador n-1) y theta_hat.
  2. N_BOOT réplicas bootstrap de theta*.
  3. Bootstrap-t (studentizado): en cada réplica se calcula
         t* = (theta* - theta_hat) / se*,
     con se² = sum_g Var(log s²_g) por el método delta,
         Var(log s²) ~ (m4/m2² - (n-3)/(n-1)) / n      (no asume normalidad).
     - Límite inferior del IC unilateral (1-alpha): theta_hat - q_{1-alpha}(t*) * se_hat
     - p-valor unilateral (calibrado bajo H0, frontera theta = 0):
         p = (1 + #{t* >= theta_hat / se_hat}) / (B + 1)
     Ambos son coherentes: IC_inferior > 0  <=>  p < alpha (salvo el +1 del p-valor).
  Se reporta también el límite inferior percentil (cuantil alpha de theta*) como referencia.

Detalle de eficiencia: Betti es un entero con pocos valores distintos por grupo, así que
remuestrear n observaciones con reemplazo equivale a sacar los conteos de cada valor de
una Multinomial(n, frecuencias observadas). Se trabaja con conteos: el parquet (~66M
filas) se lee por bloques y sólo se guarda la tabla de frecuencias.

Grupos no testables (test = NA, columna 'status'):
  - 'zero_var'  : alguna de las 4 varianzas observadas es 0 (log no definido).
  - 'degenerate': más de MAX_DEGENERATE_FRAC de las réplicas bootstrap tienen alguna
                  varianza 0 (varianzas casi nulas -> log-razón inestable).
  En el resto, las réplicas degeneradas (si las hay) se descartan y se cuentan en
  'n_boot_valid'.

Los 4 grupos son muestras independientes (padres e hijos se simularon independientemente),
así que el remuestreo independiente por grupo respeta la estructura de los datos.

Corrección por comparaciones múltiples (Benjamini-Hochberg):
  se aplica al final, una vez por FAMILIA = adh_comb (BH_FAMILY), sobre los p-valores de los
  grupos 'ok' de esa adh_comb (todos sus replicados x celltype x dimensión x radio). Los
  grupos no testables no tienen p-valor y no cuentan en el tamaño de la familia.

Salida: bootstrap_varratio_<modo>.csv en OUT_DIR, una fila por grupo, incl. p-valor
ajustado por BH dentro de su adh_comb y el tamaño de su familia (bh_family_size).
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
BETTI_PARQUET = Path("/home/adminc/Documents/admin_cc3d/Output/tda_heritability/5x5x5/"
                     "bettifrombd_05radii_rmax.parquet")
OUT_DIR = Path("/home/adminc/Documents/admin_cc3d/Figures/stats/7_heritability_topo_bd/"
               "5x5x5/bootstrap_varratio")

HETERO_MODE = "replicate"       # 'replicate' | 'pooled' (se puede cambiar con --hetero-mode)
N_BOOT = 10_000
ALPHA = 0.05
SEED = 42
MAX_DEGENERATE_FRAC = 0.05      # máx. fracción de réplicas con alguna varianza 0
N_WORKERS = 8
BATCH_ROWS = 2_000_000
BH_FAMILY = ["adh_comb"]        # BH se aplica por separado dentro de cada familia

HE, HO = "hetero", "homo"
F, P = "child", "parent"
CELLS = [(HE, F), (HE, P), (HO, F), (HO, P)]          # orden fijo de los 4 grupos
SIGNS = np.array([+1.0, -1.0, -1.0, +1.0])          # theta = he_f - he_p - ho_f + ho_p (en log)
CELL_NAMES = ["he_f", "he_p", "ho_f", "ho_p"]
BASE_KEYS = ["adh_comb", "celltype", "dimension", "radius"]


# ----------------------------------------------------------------------
# 1. TABLA DE FRECUENCIAS (lectura por bloques)
# ----------------------------------------------------------------------
def load_counts(hetero_mode: str) -> pd.DataFrame:
    """Conteo de cada valor de Betti por grupo x (morphospace_type, cohort[, replicate])."""
    t0 = time.time()
    cols = BASE_KEYS + ["morphospace_type", "cohort", "Betti"]
    if hetero_mode == "replicate":
        cols.append("morphospace_replicate")
    keys = [c for c in cols if c != "Betti"] + ["Betti"]

    pf = pq.ParquetFile(BETTI_PARQUET)
    parts, n_rows = [], 0
    for batch in pf.iter_batches(batch_size=BATCH_ROWS, columns=cols):
        df = batch.to_pandas()
        n_rows += len(df)
        if hetero_mode == "replicate":
            # homo no tiene replicado: '' para que groupby no lo descarte
            df["morphospace_replicate"] = (df["morphospace_replicate"].astype(object)
                                           .fillna("").astype(str))
        for c in ["adh_comb", "celltype", "morphospace_type", "cohort"]:
            df[c] = df[c].astype(str)
        parts.append(df.groupby(keys, observed=True, sort=False).size())
    counts = pd.concat(parts).groupby(level=list(range(len(keys)))).sum().rename("count")
    counts = counts.reset_index()
    print(f"Leídas {n_rows:,} filas -> {len(counts):,} filas de frecuencias "
          f"({time.time() - t0:.0f} s)")
    return counts


def build_tasks(counts: pd.DataFrame, hetero_mode: str) -> list:
    """Lista de (clave_grupo, {cell: (valores, conteos)}) con los 4 grupos."""
    def to_arrays(df):
        return {(m, c): (g["Betti"].to_numpy(np.float64), g["count"].to_numpy(np.int64))
                for (m, c), g in df.groupby(["morphospace_type", "cohort"], sort=False)}

    tasks = []
    for key, g in counts.groupby(BASE_KEYS, sort=True):
        if hetero_mode == "pooled":
            cells = to_arrays(g)
            tasks.append((key + ("",), cells))
        else:
            ho = to_arrays(g[g["morphospace_type"] == HO])
            he = g[g["morphospace_type"] == HE]
            for rep, gr in he.groupby("morphospace_replicate", sort=True):
                tasks.append((key + (rep,), {**to_arrays(gr), **ho}))
    return tasks


# ----------------------------------------------------------------------
# 2. BOOTSTRAP
# ----------------------------------------------------------------------
def moments(counts: np.ndarray, w: np.ndarray, n: int):
    """Para conteos (..., k) sobre valores centrados w (k): log s² y Var(log s²) (delta)."""
    c = counts.astype(np.float64)
    s1 = c @ w / n
    s2 = c @ w**2 / n
    s3 = c @ w**3 / n
    s4 = c @ w**4 / n
    m2 = s2 - s1**2                                         # momento central 2 (sesgado)
    m4 = s4 - 4 * s1 * s3 + 6 * s1**2 * s2 - 3 * s1**4      # momento central 4
    m2 = np.where(m2 > 1e-12, m2, 0.0)                      # ruido numérico -> 0
    with np.errstate(divide="ignore", invalid="ignore"):
        log_s2 = np.log(m2 * n / (n - 1))
        var_log = (m4 / m2**2 - (n - 3) / (n - 1)) / n
    return log_s2, var_log


def run_group(task, n_boot: int = N_BOOT, seed: int = SEED, index: int = 0) -> dict:
    key, cells = task
    out = dict(zip(BASE_KEYS + ["morphospace_replicate"], key))
    if any(cell not in cells for cell in CELLS):
        out["status"] = "missing_cell"
        return out

    rng = np.random.default_rng([seed, index])
    log_obs, var_obs = np.empty(4), np.empty(4)
    log_bs, var_bs = np.empty((4, n_boot)), np.empty((4, n_boot))
    for i, cell in enumerate(CELLS):
        v, cnt = cells[cell]
        n = int(cnt.sum())
        w = v - (v @ cnt) / n                               # centrado (estabilidad numérica)
        log_obs[i], var_obs[i] = moments(cnt, w, n)
        out[f"n_{CELL_NAMES[i]}"] = n
        out[f"var_{CELL_NAMES[i]}"] = float(np.exp(log_obs[i])) if np.isfinite(log_obs[i]) else 0.0
        boot_counts = rng.multinomial(n, cnt / n, size=n_boot)   # (B, k)
        log_bs[i], var_bs[i] = moments(boot_counts, w, n)

    out["ratio_he"] = out["var_he_f"] / out["var_he_p"] if out["var_he_p"] > 0 else np.nan
    out["ratio_ho"] = out["var_ho_f"] / out["var_ho_p"] if out["var_ho_p"] > 0 else np.nan
    if not np.all(np.isfinite(log_obs)):
        out["status"] = "zero_var"
        return out

    theta_hat = float(SIGNS @ log_obs)
    se_hat = float(np.sqrt(var_obs.sum()))
    valid = np.all(np.isfinite(log_bs), axis=0)
    out.update(theta_hat=theta_hat, se_hat=se_hat, n_boot_valid=int(valid.sum()))
    if 1 - valid.mean() > MAX_DEGENERATE_FRAC:
        out["status"] = "degenerate"
        return out

    theta_b = SIGNS @ log_bs[:, valid]
    se_b = np.sqrt(var_bs[:, valid].sum(axis=0))
    t_b = (theta_b - theta_hat) / se_b
    t_obs = theta_hat / se_hat
    out.update(
        t_obs=t_obs,
        ci_lower=theta_hat - np.quantile(t_b, 1 - ALPHA) * se_hat,
        ci_lower_percentile=float(np.quantile(theta_b, ALPHA)),
        p_value=(1 + int(np.sum(t_b >= t_obs))) / (len(t_b) + 1),
        status="ok",
    )
    return out


def _run_chunk(args):
    chunk, start, n_boot = args
    return [run_group(t, n_boot=n_boot, index=start + j) for j, t in enumerate(chunk)]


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
    hetero_mode = arg("--hetero-mode", HETERO_MODE)
    n_boot = arg("--n-boot", N_BOOT, int)
    workers = arg("--workers", N_WORKERS, int)
    max_groups = arg("--max-groups", 0, int)
    assert hetero_mode in ("pooled", "replicate"), hetero_mode

    t0 = time.time()
    counts = load_counts(hetero_mode)
    tasks = build_tasks(counts, hetero_mode)
    del counts
    if max_groups:
        tasks = tasks[:max_groups]
    print(f"Grupos: {len(tasks):,} | modo hetero: {hetero_mode} | B = {n_boot:,} | "
          f"workers: {workers}")

    chunk_size = 200
    jobs = [(tasks[s:s + chunk_size], s, n_boot) for s in range(0, len(tasks), chunk_size)]
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for i, res in enumerate(ex.map(_run_chunk, jobs), start=1):
            rows.extend(res)
            if i % 10 == 0 or i == len(jobs):
                print(f"  {len(rows):>7,}/{len(tasks):,} grupos | {time.time() - t0:5.0f} s",
                      flush=True)

    res = pd.DataFrame(rows)
    ok = res["status"].eq("ok")
    res["p_adj_bh"] = np.nan
    res["bh_family_size"] = np.nan
    for _, fam in res[ok].groupby(BH_FAMILY):
        idx = fam.index
        res.loc[idx, "p_adj_bh"] = bh_adjust(res.loc[idx, "p_value"].to_numpy())
        res.loc[idx, "bh_family_size"] = len(idx)
    res["reject_h0"] = res["ci_lower"] > 0                 # IC unilateral excluye el 0
    res["reject_h0_bh"] = res["p_adj_bh"] < ALPHA
    res["n_boot"], res["alpha"], res["hetero_mode"] = n_boot, ALPHA, hetero_mode
    if hetero_mode == "pooled":
        res = res.drop(columns="morphospace_replicate")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_csv = OUT_DIR / (f"bootstrap_varratio_{hetero_mode}"
                         f"{'_TEST' if max_groups else ''}.csv")
    res.to_csv(out_csv, index=False)

    print(f"\nEstado de los grupos:\n{res['status'].value_counts().to_string()}")
    s = res[ok]
    print(f"\nTestados: {len(s):,} | IC inferior > 0: {int(s['reject_h0'].sum()):,} "
          f"({s['reject_h0'].mean():.1%}) | BH < {ALPHA} (familia {'+'.join(BH_FAMILY)}): "
          f"{int(s['reject_h0_bh'].sum()):,} ({s['reject_h0_bh'].mean():.1%})")
    print(f"Tamaño de familia BH: {s['bh_family_size'].describe()[['min', '50%', 'max']].to_dict()}")
    print("\nPor dimensión x celltype (fracción con IC inferior > 0 / BH significativo):")
    print(s.groupby(["dimension", "celltype"])[["reject_h0", "reject_h0_bh"]].mean()
          .round(3).to_string())
    print(f"\nGuardado: {out_csv} ({time.time() - t0:.0f} s)")
