"""
Pairwise two-sample KS tests between morphospace distance distributions.

Each distribution = all pairwise Wasserstein distances of one morphospace
(one morphospace_id) for one celltype-dimension group.

Per celltype-dimension group (6 groups), every pair of morphospaces is compared:
    hetero-homo     (main comparison)
    hetero-hetero   (sanity check)
    homo-homo       (sanity check)

Distributions are loaded one at a time from Parquet, so memory stays small
(~7 MB per distribution of 885,115 float64 values).

Output: one CSV row per KS test.
"""
import itertools
import time
from pathlib import Path

import duckdb
import pandas as pd
from scipy.stats import ks_2samp

# ============================ CONFIG ============================
PARQUET_PATH = "/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/kolmogorov_distances/wasserstein_all_distances.parquet"
OUTPUT_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/kolmogorov_distances")
OUTPUT_CSV = OUTPUT_DIR / "ks_pairwise_results.csv"

CELLTYPES = ["X", "A", "B"]
DIMENSIONS = ["dim0", "dim1"]
MORPHOSPACE_TYPES = ["hetero", "homo"]

KS_METHOD = "asymp"        # with n ~ 885k the exact method is unnecessary and slow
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


def comparison_label(type_1, type_2):
    return "-".join(sorted([type_1, type_2]))   # hetero-hetero, hetero-homo, homo-homo


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    con = duckdb.connect()
    con.execute(f"SET memory_limit = '{DUCKDB_MEMORY_LIMIT}'")
    con.execute(f"SET threads = {DUCKDB_THREADS}")

    ids_by_type = {t: list_morphospace_ids(con, t) for t in MORPHOSPACE_TYPES}
    all_ids = [(t, mid) for t in MORPHOSPACE_TYPES for mid in ids_by_type[t]]
    for t in MORPHOSPACE_TYPES:
        print(f"{t}: {len(ids_by_type[t])} morphospaces")

    results = []
    for celltype, dimension in itertools.product(CELLTYPES, DIMENSIONS):
        t0 = time.time()
        # 20 distributions x ~7 MB = ~140 MB: fine to keep the group in memory
        dists = {mid: load_distribution(con, mid, celltype, dimension) for _, mid in all_ids}

        for (type_1, id_1), (type_2, id_2) in itertools.combinations(all_ids, 2):
            res = ks_2samp(dists[id_1], dists[id_2], method=KS_METHOD)
            results.append({
                "celltype": celltype,
                "dimension": dimension,
                "comparison": comparison_label(type_1, type_2),
                "morphospace_id_1": id_1,
                "morphospace_id_2": id_2,
                "n_1": len(dists[id_1]),
                "n_2": len(dists[id_2]),
                "D": res.statistic,
                "p_value": res.pvalue,
            })
        print(f"{celltype}-{dimension}: done in {time.time() - t0:.1f} s")
        del dists

    df = pd.DataFrame(results)
    df.to_csv(OUTPUT_CSV, index=False)
    print(f"\n{len(df)} tests saved to {OUTPUT_CSV}")
    print(df.groupby(["celltype", "dimension", "comparison"]).size().unstack())


if __name__ == "__main__":
    main()
