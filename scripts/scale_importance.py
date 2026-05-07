"""
process_scale_importance.py

Iterates over all nested folders under 'resultados_batch_topkat_hetero' and
'resultados_batch_topkat_homo', reads each 'scale_importance.csv', filters
rows where pval <= 0.05, and writes a single output CSV with columns:
    type        - 'homo' or 'hetero' (from the main folder name)
    combination - e.g. '1_1_1', '34_34_67' (from the subfolder name)
    thresh      - threshold value
    pval        - p-value

Usage:
    python process_scale_importance.py [--root ROOT_DIR] [--output OUTPUT_FILE]

Defaults:
    --root    Current working directory (where the main folders live)
    --output  significant_results.csv (written in the root dir)
"""

import argparse
import os
import re
import pandas as pd

os.chdir('/home/adminc/Documents/admin_cc3d/Output/heritability_topkat/heritability_topkat')

# ── Configuration ─────────────────────────────────────────────────────────────

MAIN_FOLDERS = {
    "resultados_batch_topkat_homo": "homo",
    "resultados_batch_topkat_hetero": "hetero",
}

# Subfolder pattern: heritability_centroids_<combination>
SUBFOLDER_PATTERN = re.compile(r"^heritability_centroids_(.+)$")

PVAL_THRESHOLD = 0.05
TARGET_FILE = "scale_importance.csv"

# ── Processing ─────────────────────────────────────────────────────────────────

def collect_significant_rows(root_dir: str) -> pd.DataFrame:
    records = []

    for main_folder, type_label in MAIN_FOLDERS.items():
        main_path = os.path.join(root_dir, main_folder)

        if not os.path.isdir(main_path):
            print(f"[SKIP] Main folder not found: {main_path}")
            continue

        for subfolder in sorted(os.listdir(main_path)):
            match = SUBFOLDER_PATTERN.match(subfolder)
            if not match:
                continue  # not a recognised subfolder

            combination = match.group(1)  # e.g. '1_1_1' or '34_34_67'
            csv_path = os.path.join(main_path, subfolder, TARGET_FILE)

            if not os.path.isfile(csv_path):
                print(f"[SKIP] File not found: {csv_path}")
                continue

            try:
                df = pd.read_csv(csv_path)
            except Exception as exc:
                print(f"[ERROR] Could not read {csv_path}: {exc}")
                continue

            # Validate expected columns
            missing = [c for c in ("thresh", "pval") if c not in df.columns]
            if missing:
                print(f"[ERROR] Missing columns {missing} in {csv_path}")
                continue

            significant = df[df["pval"] <= PVAL_THRESHOLD].copy()

            if significant.empty:
                continue

            significant.insert(0, "type", type_label)
            significant.insert(1, "combination", combination)

            records.append(significant[["type", "combination", "thresh", "pval"]])

    if records:
        return pd.concat(records, ignore_index=True)
    else:
        return pd.DataFrame(columns=["type", "combination", "thresh", "pval"])


def main():
    parser = argparse.ArgumentParser(description="Filter scale_importance.csv files by pval <= 0.05")
    parser.add_argument(
        "--root",
        default=os.getcwd(),
        help="Root directory containing the main folders (default: current directory)",
    )
    parser.add_argument(
        "--output",
        default="significant_results.csv",
        help="Output CSV file name (default: significant_results.csv)",
    )
    args = parser.parse_args()

    root_dir = os.path.abspath(args.root)
    output_path = os.path.join(root_dir, args.output)

    print(f"Root directory : {root_dir}")
    print(f"Output file    : {output_path}")
    print(f"P-value cutoff : <= {PVAL_THRESHOLD}\n")

    result = collect_significant_rows(root_dir)

    result.to_csv(output_path, index=False)
    print(f"\nDone. {len(result)} significant row(s) written to '{output_path}'.")


if __name__ == "__main__":
    main()
