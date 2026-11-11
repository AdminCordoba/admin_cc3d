"""
Summarize the pairwise KS results and test hetero vs homo at the morphospace level.

Why a permutation test on D instead of the KS p-values:
  - With ~885k distances per distribution, KS p-values are ~0 for any tiny
    difference, so even replicate-vs-replicate (hetero-hetero, homo-homo)
    comparisons come out "significant".
  - Distances within a matrix are not independent (each simulation appears
    in ~1330 pairs), which the KS p-value assumes.

The independent units are the 20 morphospaces (10 hetero, 10 homo). For each
celltype-dimension group we build the 20x20 matrix of KS D values and ask:
is the mean between-type D (hetero-homo) larger than the mean within-type D
(hetero-hetero + homo-homo)? The null distribution comes from enumerating
all C(20,10) = 184,756 ways to split the 20 morphospaces into two groups of 10.
(Same logic as ANOSIM/PERMANOVA on a dissimilarity matrix.)
"""
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

# ============================ CONFIG ============================
INPUT_CSV = Path("/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/kolmogorov_distances/ks_pairwise_results.csv")
OUTPUT_DIR = INPUT_CSV.parent
SUMMARY_CSV = OUTPUT_DIR / "ks_summary_by_comparison.csv"
PERMUTATION_CSV = OUTPUT_DIR / "ks_permutation_test.csv"

TYPE_A = "hetero"
TYPE_B = "homo"
# ================================================================


def build_d_matrix(group_df):
    ids = sorted(set(group_df["morphospace_id_1"]) | set(group_df["morphospace_id_2"]))
    index = {mid: i for i, mid in enumerate(ids)}
    D = np.zeros((len(ids), len(ids)))
    for row in group_df.itertuples():
        i, j = index[row.morphospace_id_1], index[row.morphospace_id_2]
        D[i, j] = D[j, i] = row.D
    return ids, D


def between_minus_within(D, labels):
    """labels: (n_labelings, n) bool array. Returns mean(between D) - mean(within D)."""
    labels = labels.astype(float)
    n = D.shape[0]
    n_a = labels.sum(axis=1)
    n_between = n_a * (n - n_a)
    n_within = n * (n - 1) / 2 - n_between
    between_sum = np.einsum("ki,ij,kj->k", labels, D, 1 - labels)
    within_sum = D.sum() / 2 - between_sum
    return between_sum / n_between - within_sum / n_within


def permutation_test(ids, D):
    observed_labels = np.array([[mid.startswith(TYPE_A) for mid in ids]])
    n_a = int(observed_labels.sum())
    combos = np.array(list(itertools.combinations(range(len(ids)), n_a)))
    all_labels = np.zeros((len(combos), len(ids)), dtype=bool)
    all_labels[np.arange(len(combos))[:, None], combos] = True

    observed = between_minus_within(D, observed_labels)[0]
    null = between_minus_within(D, all_labels)
    p_value = np.mean(null >= observed - 1e-12)
    return observed, p_value, len(null)


def main():
    df = pd.read_csv(INPUT_CSV)

    summary = (df.groupby(["celltype", "dimension", "comparison"])["D"]
                 .agg(["count", "median", "mean", "min", "max"])
                 .reset_index())
    summary.to_csv(SUMMARY_CSV, index=False)
    print("KS D by comparison:\n")
    print(summary.to_string(index=False))

    perm_rows = []
    for (celltype, dimension), group_df in df.groupby(["celltype", "dimension"]):
        ids, D = build_d_matrix(group_df)
        observed, p_value, n_perm = permutation_test(ids, D)
        perm_rows.append({
            "celltype": celltype,
            "dimension": dimension,
            "mean_D_between_minus_within": observed,
            "p_value_permutation": p_value,
            "n_labelings": n_perm,
        })
    perm = pd.DataFrame(perm_rows)
    perm.to_csv(PERMUTATION_CSV, index=False)
    print("\nPermutation test (hetero vs homo, morphospaces as units):\n")
    print(perm.to_string(index=False))


if __name__ == "__main__":
    main()
