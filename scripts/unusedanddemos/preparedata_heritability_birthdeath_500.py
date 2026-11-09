import re
from pathlib import Path
import pandas as pd

"""
Recorre la estructura de carpetas de 'tda_heritability_500' (solo las
subcarpetas 'birthsdeaths_global' y 'birthsdeaths_celltypes'), lee todos
los CSV de persistencia (dimension, birth, death) que cuelgan
DIRECTAMENTE de esas subcarpetas y los concatena en un único DataFrame,
agregando columnas derivadas del nombre de cada archivo:

    - adh_comb           : fijo, "50_50_50" para todas las simulaciones
                            de este dataset (no hay carpeta heritability_X_Y_Z)
    - morphospace_type    : 'hetero' u 'homo', deducido de la ESTRUCTURA
                            del nombre del csv (ver get_morphospace_type)
    - sim_id              : nombre del archivo csv
    - celltype             : 'A', 'B' o 'X' (si no trae ni _A ni _B)
    - cohort               : 'f1' o 'parental'
    - source_dataset      : 'birthsdeaths_global' o 'birthsdeaths_celltypes'
                             (columna extra, útil para trazabilidad; bórrala
                             si no la necesitas)

Estructura esperada:

tda_heritability_500/
├── birthsdeaths_global/
│       *.csv
└── birthsdeaths_celltypes/
        *.csv

Ejemplos de nombres de archivo:
    hetero: 16.26_43.46_40.49_59.31_80.08_46.32_53.47_26.47_56.67_53.98_f1_16_30500_centroides.csv
    homo:   50_50_50_129_30500_centroides.csv

(A diferencia de la versión anterior, aquí ya no hay subcarpetas
heritability_X_Y_Z ni hetero/homo: los csv están directamente dentro de
cada una de las dos carpetas de interés, y ya no traen los tokens
'hetero'/'homo' en el nombre.)
"""

# ----------------------- Config ----------------------- #
BASE_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/dummy_for_tests/tda_heritability_500")
TARGET_SUBDIRS = ["birthsdeaths_global", "birthsdeaths_celltypes"]
FIXED_ADH_COMB = "50_50_50"
OUTPUT_FILENAME = "heritability_birthsdeaths_500.csv"

# Regex para detectar valores de adhesión con decimales (p. ej. "16.26"),
# que son la firma de los nombres 'hetero'. Los 'homo' solo traen enteros
# (siempre "50_50_50_..."), así que la ausencia de un decimal así basta
# para clasificarlos.
HETERO_DECIMAL_RE = re.compile(r"\d+\.\d+")
# -------------------------------------------------------- #


def get_morphospace_type(stem: str) -> str:
    """
    Ya no hay tokens literales 'hetero'/'homo' en el nombre del csv, así
    que se deduce de la ESTRUCTURA del nombre:

    - hetero: valores de adhesión con decimales, p. ej.
      '16.26_43.46_40.49_59.31_80.08_46.32_53.47_26.47_56.67_53.98_f1_16_30500_centroides'
    - homo: solo enteros, siempre arrancando en '50_50_50_...', p. ej.
      '50_50_50_129_30500_centroides'
    """
    if HETERO_DECIMAL_RE.search(stem):
        return "hetero"
    return "homo"


def get_celltype_and_core_stem(stem: str):
    """
    A partir del nombre de archivo sin extensión, determina celltype
    ('A', 'B' o 'X') y devuelve el stem sin el sufijo _A/_B, y sin el
    sufijo '_centroides'.
    """
    if stem.endswith("_A"):
        celltype = "A"
        core = stem[: -len("_A")]
    elif stem.endswith("_B"):
        celltype = "B"
        core = stem[: -len("_B")]
    else:
        celltype = "X"
        core = stem

    if core.endswith("_centroides"):
        core = core[: -len("_centroides")]

    return celltype, core


def get_cohort(core_stem: str, morphospace_type: str) -> str:
    """
    Para 'hetero': si el nombre contiene el token 'f1' -> 'f1', si no -> 'parental'.
    Para 'homo'  : se extrae el número inmediatamente antes de '_30500';
                   101-200 -> 'f1', 1-100 -> 'parental'.
    """
    if morphospace_type == "hetero":
        if re.search(r"(^|_)f1(_|$)", core_stem):
            return "f1"
        return "parental"

    elif morphospace_type == "homo":
        m = re.search(r"_(\d+)_30500$", core_stem)
        if not m:
            raise ValueError(
                f"No se pudo extraer el número antes de '_30500' en: {core_stem}"
            )
        num = int(m.group(1))
        if 101 <= num <= 200:
            return "f1"
        elif 1 <= num <= 100:
            return "parental"
        else:
            raise ValueError(
                f"Número fuera de rango esperado (1-200) en: {core_stem} -> {num}"
            )

    raise ValueError(f"morphospace_type desconocido: {morphospace_type}")


def main():
    dfs = []
    n_files_ok = 0
    n_files_error = 0

    for subdir_name in TARGET_SUBDIRS:
        subdir_path = BASE_DIR / subdir_name
        if not subdir_path.is_dir():
            print(f"[AVISO] No existe la carpeta: {subdir_path}")
            continue

        csv_files = sorted(subdir_path.glob("*.csv"))

        for csv_path in csv_files:
            sim_id = csv_path.name  # nombre completo del archivo csv
            stem = csv_path.stem

            try:
                morphospace_type = get_morphospace_type(stem)
                celltype, core_stem = get_celltype_and_core_stem(stem)
                cohort = get_cohort(core_stem, morphospace_type)

                df = pd.read_csv(csv_path)

                df["adh_comb"] = FIXED_ADH_COMB
                df["morphospace_type"] = morphospace_type
                df["sim_id"] = sim_id
                df["celltype"] = celltype
                df["cohort"] = cohort
                df["source_dataset"] = subdir_name

                dfs.append(df)
                n_files_ok += 1

            except Exception as e:
                n_files_error += 1
                print(f"[ERROR] {csv_path}: {e}")

    if not dfs:
        raise RuntimeError("No se encontró ningún csv válido. Revisa BASE_DIR y la estructura de carpetas.")

    combined = pd.concat(dfs, ignore_index=True)

    print(f"\nArchivos leídos correctamente: {n_files_ok}")
    print(f"Archivos con error: {n_files_error}")
    print(f"Shape final del DataFrame combinado: {combined.shape}")
    print(combined.head())

    output_path = BASE_DIR / OUTPUT_FILENAME
    combined.to_csv(output_path, index=False)
    print(f"\nGuardado en: {output_path}")

    return combined


if __name__ == "__main__":
    main()
