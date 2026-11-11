"""
Pooled KS D (hetero vs homo) with a permutation test over morphospaces.

For each celltype-dimension group:
  1. Pool the 10 hetero distributions and the 10 homo distributions and
     compute the KS D between the two pooled samples (observed effect size).
  2. Build the null distribution of pooled D by relabeling the 20
     MORPHOSPACES (not individual distances) into every possible 10/10 split.
  3. p-value = fraction of splits with pooled D >= observed pooled D.

Speed trick: each morphospace's empirical CDF is evaluated once on a common
grid (quantiles of all values in the group). The pooled CDF of any split is
the mean of its 10 member CDFs, so every split's D is one row of a matrix
product. Since a split and its complement give the same D, only the
C(19,9) = 92,378 splits that keep morphospace 0 on side A are enumerated.

The grid approximation of D is checked against the exact pooled KS D
(scipy, on the full concatenated samples) and both are reported.
The naive pooled KS p-value is also saved, for comparison only: it treats
each distance as independent and is not a valid inference here.
"""
import itertools
import time
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
from scipy.stats import ks_2samp

# ============================ CONFIG ============================
PARQUET_PATH = "/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/kolmogorov_distances/wasserstein_all_distances.parquet"
OUTPUT_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/kolmogorov_distances")
RESULTS_CSV = OUTPUT_DIR / "ks_pooled_permutation.csv"
NULL_NPZ = OUTPUT_DIR / "ks_pooled_permutation_null.npz"   # null D per group, for plotting

CELLTYPES = ["X", "A", "B"]
DIMENSIONS = ["dim0", "dim1"]
TYPE_A = "hetero"
TYPE_B = "homo"

N_GRID = 10_000            # CDF evaluation points; approximation error of D ~ 1/N_GRID
CHUNK_SIZE = 4_000         # splits per matrix product (memory ~ CHUNK_SIZE * N_GRID * 4 bytes)
DUCKDB_MEMORY_LIMIT = "4GB"
DUCKDB_THREADS = 4
# ================================================================


def list_morphospace_ids(con, morphospace_type):
    rows = con.execute(
        f"SELECT DISTINCT morphospace_id FROM read_parquet('{PARQUET_PATH}') "
        "WHERE morphospace_type = ? ORDER BY morphospace_id",
        [morphospace_type],
    ).fetchall()
    return [r[0] for r in rows]


def load_distribution(con, morphospace_id, celltype, dimension):
    return con.execute(
        f"SELECT distance FROM read_parquet('{PARQUET_PATH}') "
        "WHERE morphospace_id = ? AND celltype = ? AND dimension = ?",
        [morphospace_id, celltype, dimension],
    ).fetchnumpy()["distance"]


def ecdf_matrix(sorted_samples, grid):
    """(n_morphospaces, n_grid) matrix of each sample's ECDF evaluated on grid."""
    return np.vstack([
        np.searchsorted(x, grid, side="right") / len(x) for x in sorted_samples
    ]).astype(np.float32)


def enumerate_half_splits(n_total, n_side_a):
    """Bool (n_splits, n_total): all splits with index 0 on side A (one per split/complement pair)."""
    combos = [(0,) + c for c in itertools.combinations(range(1, n_total), n_side_a - 1)]
    labels = np.zeros((len(combos), n_total), dtype=bool)
    for k, c in enumerate(combos):
        labels[k, list(c)] = True
    return labels


def pooled_d_for_splits(labels, F, n_side_a):
    """Pooled KS D for each split: max |mean CDF(side A) - mean CDF(side B)|."""
    n_side_b = labels.shape[1] - n_side_a
    weights = np.where(labels, 1.0 / n_side_a, -1.0 / n_side_b).astype(np.float32)
    d = np.empty(len(labels), dtype=np.float32)
    for start in range(0, len(labels), CHUNK_SIZE):
        stop = start + CHUNK_SIZE
        d[start:stop] = np.abs(weights[start:stop] @ F).max(axis=1)
    return d


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    con = duckdb.connect()
    con.execute(f"SET memory_limit = '{DUCKDB_MEMORY_LIMIT}'")
    con.execute(f"SET threads = {DUCKDB_THREADS}")

    ids_a = list_morphospace_ids(con, TYPE_A)
    ids_b = list_morphospace_ids(con, TYPE_B)
    all_ids = ids_a + ids_b
    observed_labels = np.array([[mid in ids_a for mid in all_ids]])
    split_labels = enumerate_half_splits(len(all_ids), len(ids_a))
    print(f"{TYPE_A}: {len(ids_a)}, {TYPE_B}: {len(ids_b)}, splits enumerated: {len(split_labels):,}")

    rows, null_store = [], {}
    for celltype, dimension in itertools.product(CELLTYPES, DIMENSIONS):
        t0 = time.time()
        samples = [np.sort(load_distribution(con, mid, celltype, dimension)) for mid in all_ids]

        # exact pooled KS on the full concatenated samples
        pooled_a = np.concatenate(samples[:len(ids_a)])
        pooled_b = np.concatenate(samples[len(ids_a):])
        exact = ks_2samp(pooled_a, pooled_b, method="asymp")
        del pooled_a, pooled_b

        # common grid = quantiles of all values in the group
        all_values = np.concatenate(samples)
        grid = np.quantile(all_values, np.linspace(0, 1, N_GRID))
        del all_values
        F = ecdf_matrix(samples, grid)
        del samples

        observed_d = pooled_d_for_splits(observed_labels, F, len(ids_a))[0]
        null_d = pooled_d_for_splits(split_labels, F, len(ids_a))
        p_value = np.mean(null_d >= observed_d - 1e-7)

        rows.append({
            "celltype": celltype,
            "dimension": dimension,
            "pooled_D_exact": exact.statistic,
            "pooled_D_grid": float(observed_d),
            "null_D_median": float(np.median(null_d)),
            "null_D_95pct": float(np.quantile(null_d, 0.95)),
            "p_value_permutation": p_value,
            "n_splits": len(null_d),
            "naive_pooled_ks_p_value": exact.pvalue,   # NOT valid: treats distances as independent
        })
        null_store[f"{celltype}_{dimension}"] = null_d
        print(f"{celltype}-{dimension}: D={exact.statistic:.4f}  p_perm={p_value:.2e}  "
              f"({time.time() - t0:.1f} s)")

    results = pd.DataFrame(rows)
    results.to_csv(RESULTS_CSV, index=False)
    np.savez_compressed(NULL_NPZ, **null_store)
    print("\n" + results.to_string(index=False))
    print(f"\nSaved {RESULTS_CSV} and {NULL_NPZ}")


if __name__ == "__main__":
    main()
