import re
from pathlib import Path
import pandas as pd

"""
Recorre la estructura de carpetas de 'tda_heritability' (solo las subcarpetas
'birthdeath_global' y 'birthdeath_tipocelulares'), lee todos los CSV de
persistencia (dimension, birth, death) y los concatena en un único DataFrame,
agregando columnas derivadas del nombre de las carpetas y de los archivos:

    - adh_comb          : triplete "X_Y_Z" tomado de la carpeta heritability_X_Y_Z
    - morphospace_type   : 'hetero' o 'homo'
    - sim_id             : nombre del archivo csv
    - celltype            : 'A', 'B' o 'X' (si no trae ni _A ni _B)
    - cohort              : 'f1' o 'parental'
    - source_dataset     : 'birthdeath_global' o 'birthdeath_tipocelulares'
                             (columna extra, útil para trazabilidad; bórrala
                             si no la necesitas)

Estructura esperada:

tda_heritability/
├── birthdeath_global/
│   └── heritability_1_1_1/
│       ├── heritability_hetero_1_1_1/
│       │       *.csv
│       └── heritability_homo_1_1_1/
│               *.csv
└── birthdeath_tipocelulares/
    └── ... (misma estructura)
"""

BASE_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_heritability")
TARGET_SUBDIRS = ["birthdeath_global", "birthdeath_tiposcelulares"]

def get_adh_comb(heritability_folder_name: str) -> str:
    """
    'heritability_1_1_1'   -> '1_1_1'
    'heritability_17_83_83' -> '17_83_83'
    """
    m = re.match(r"heritability_(.+)$", heritability_folder_name)
    if not m:
        raise ValueError(f"No se pudo extraer adh_comb de: {heritability_folder_name}")
    return m.group(1)

def get_morphospace_type(morpho_folder_name: str) -> str:
    """
    'heritability_hetero_1_1_1' -> 'hetero'
    'heritability_homo_1_1_1'   -> 'homo'
    """
    if "hetero" in morpho_folder_name:
        return "hetero"
    elif "homo" in morpho_folder_name:
        return "homo"
    raise ValueError(f"No se pudo determinar morphospace_type de: {morpho_folder_name}")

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

        heritability_folders = sorted(
            p for p in subdir_path.iterdir() if p.is_dir() and p.name.startswith("heritability_")
        )

        for herit_folder in heritability_folders:
            try:
                adh_comb = get_adh_comb(herit_folder.name)
            except ValueError as e:
                print(f"[ERROR] {e}")
                continue

            morpho_folders = sorted(p for p in herit_folder.iterdir() if p.is_dir())

            for morpho_folder in morpho_folders:
                try:
                    morphospace_type = get_morphospace_type(morpho_folder.name)
                except ValueError as e:
                    print(f"[ERROR] {e}")
                    continue

                csv_files = sorted(morpho_folder.glob("*.csv"))

                for csv_path in csv_files:
                    sim_id = csv_path.name  # nombre completo del archivo csv
                    stem = csv_path.stem

                    try:
                        celltype, core_stem = get_celltype_and_core_stem(stem)
                        cohort = get_cohort(core_stem, morphospace_type)

                        df = pd.read_csv(csv_path)

                        df["adh_comb"] = adh_comb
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

    combined.to_csv(BASE_DIR / "heritability_birthdeath.csv", index=False)
    print(f"\nGuardado en: {BASE_DIR / 'heritability_birthdeath.csv'}")

    return combined
    print(combined['celltype'].unique())

if __name__ == "__main__":
    main()
