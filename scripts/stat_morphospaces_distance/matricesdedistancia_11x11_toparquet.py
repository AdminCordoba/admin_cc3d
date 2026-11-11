import pandas as pd
import duckdb

# convert_distances_to_parquet.py
# ---------------- config ----------------
CSV_PATH = "/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/wasserstein_all_distances.csv"
PARQUET_PATH = "/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/wasserstein_all_distances.parquet"
# MEMORY_LIMIT = "4GB"
# TEMP_DIR = "/home/adminc/Documents/admin_cc3d/Output/tmp_duckdb"
# THREADS = 4
# # ----------------------------------------

# con = duckdb.connect()
# con.execute(f"SET memory_limit = '{MEMORY_LIMIT}'")
# con.execute(f"SET temp_directory = '{TEMP_DIR}'")
# con.execute(f"SET threads = {THREADS}")
# con.execute("SET preserve_insertion_order = false")  # lowers memory use while streaming

# con.execute(f"""
#     COPY (
#         SELECT morphospace_type, morphospace_id, celltype, dimension,
#                sim1, sim2, distance
#         FROM read_csv('{CSV_PATH}', header = true)
#     ) TO '{PARQUET_PATH}' (FORMAT parquet, COMPRESSION zstd)
# """)
# print("done")

# summarize_groups.py
print(duckdb.sql(f"""
    SELECT morphospace_type, morphospace_id, celltype, dimension,
           count(*) AS n, avg(distance) AS mean_d, median(distance) AS median_d
    FROM '{PARQUET_PATH}'
    GROUP BY ALL
    ORDER BY ALL
""").df().to_string())