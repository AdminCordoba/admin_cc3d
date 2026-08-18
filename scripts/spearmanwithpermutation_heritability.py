"""
Grouped Spearman correlation test: parental vs f1 cohorts (pooled pairing).

For each (adh_comb, celltype, radius, morphospace_type) subset, this pairs
EVERY parental replicate with EVERY f1 replicate (Cartesian product) and
runs a Spearman correlation on the pooled set, for Betti_0 and Betti_1
separately.

Note: pooled pairs are not independent observations (each replicate is
reused across multiple pairs), so spearmanr's own p-value is
anti-conservative. A label-shuffling permutation test is used instead to
get a valid p-value for the pooled rho (see permutation_pvalue()).
"""

from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# ---------------- Config ----------------
INPUT_CSV = Path("your_data.csv")          # <-- update path
OUTPUT_CSV = Path("spearman_results.csv")

GROUP_COLS = ["adh_comb", "celltype", "radius", "morphospace_type"]
COHORT_COL = "cohort"
PARENTAL_LABEL = "parental"
F1_LABEL = "f1"
SIM_ID_COL = "sim_id"
METRICS = ["Betti_0", "Betti_1"]
MIN_REPLICATES = 2  # each cohort needs at least this many replicates in a subset

RUN_PERMUTATION_TEST = True   # set False to skip and only report the (biased) spearmanr p-value
N_PERMUTATIONS = 2000         # more = more precise p-value, but slower
RANDOM_SEED = 42


def load_data(path: Path) -> pd.DataFrame:
    return pd.read_csv(path)


def cohort_values(df_subset: pd.DataFrame, metric: str):
    """
    Return (parental_values, f1_values) for one metric within a single
    (adh_comb, celltype, radius, morphospace_type) subset.
    """
    parental = df_subset.loc[df_subset[COHORT_COL] == PARENTAL_LABEL, metric].to_numpy()
    f1 = df_subset.loc[df_subset[COHORT_COL] == F1_LABEL, metric].to_numpy()
    return parental, f1


def pooled_pairs(parental, f1):
    """
    Cartesian product: pair every parental replicate with every f1
    replicate. Returns (x_vals, y_vals) ready for spearmanr.
    """
    x_vals, y_vals = zip(*product(parental, f1))
    return x_vals, y_vals


def permutation_pvalue(parental, f1, observed_rho, n_permutations, rng):
    """
    Label-shuffling permutation test for the pooled Spearman rho.

    Repeatedly reassigns the combined parental+f1 values to two random
    groups of the same sizes, recomputes the pooled rho each time, and
    compares against the observed rho. This preserves the pooling
    structure (same group sizes, same reuse pattern) while breaking the
    link between cohort label and value, giving a valid null distribution.
    """
    combined = np.concatenate([parental, f1])
    n_parental = len(parental)
    n_extreme = 0

    for _ in range(n_permutations):
        rng.shuffle(combined)
        perm_parental = combined[:n_parental]
        perm_f1 = combined[n_parental:]
        x_vals, y_vals = pooled_pairs(perm_parental, perm_f1)
        perm_rho, _ = spearmanr(x_vals, y_vals)
        if abs(perm_rho) >= abs(observed_rho):
            n_extreme += 1

    # +1/+1 correction avoids reporting an impossible p-value of exactly 0
    return (n_extreme + 1) / (n_permutations + 1)


def run_spearman_by_group(df: pd.DataFrame, metric: str, rng: np.random.Generator) -> pd.DataFrame:
    rows = []
    for keys, subset in df.groupby(GROUP_COLS):
        parental, f1 = cohort_values(subset, metric)

        if len(parental) < MIN_REPLICATES or len(f1) < MIN_REPLICATES:
            rows.append(
                dict(zip(GROUP_COLS, keys), metric=metric, n_parental=len(parental),
                     n_f1=len(f1), n_pairs=0, rho=None, pval_spearmanr=None,
                     pval_permutation=None, note="too_few_replicates")
            )
            continue

        x_vals, y_vals = pooled_pairs(parental, f1)
        rho, pval_spearmanr = spearmanr(x_vals, y_vals)

        pval_permutation = None
        if RUN_PERMUTATION_TEST:
            pval_permutation = permutation_pvalue(parental, f1, rho, N_PERMUTATIONS, rng)

        rows.append(
            dict(zip(GROUP_COLS, keys), metric=metric, n_parental=len(parental),
                 n_f1=len(f1), n_pairs=len(x_vals), rho=rho,
                 pval_spearmanr=pval_spearmanr, pval_permutation=pval_permutation,
                 note="ok")
        )

    return pd.DataFrame(rows)


def main():
    df = load_data(INPUT_CSV)
    rng = np.random.default_rng(RANDOM_SEED)

    results = pd.concat(
        [run_spearman_by_group(df, metric, rng) for metric in METRICS],
        ignore_index=True,
    )

    results.to_csv(OUTPUT_CSV, index=False)
    print(f"Wrote {len(results)} rows to {OUTPUT_CSV}")
    print(results.head(20))


if __name__ == "__main__":
    main()
