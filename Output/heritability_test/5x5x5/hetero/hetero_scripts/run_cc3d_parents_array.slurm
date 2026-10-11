#!/bin/bash
##########################################################################
# CC3D — heredabilidad, heterogeneidad: PADRES (hetero_morphospace)      #
# Una tarea del array = una fila de hetero_adh_df = 100 simulaciones     #
# REVISAR ANTES DE USAR:                                                 #
#   - <partition_name>: correr `sinfo` en el headnode                    #
#   - --array=0-N%K : N = len(hetero_adh_df)-1                           #
#                      (125 combos x 10 draws = 1250 filas -> 0-1249)    #
#   - --time        : tiempo para 100 simulaciones, con margen           #
##########################################################################
#SBATCH --job-name=cc3d_hetero_parents
#SBATCH --partition=debug
#SBATCH --array=0-1249%9
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --output=/scratch/jessicac/logs/%x_%A_%a.out
#SBATCH --error=/scratch/jessicac/logs/%x_%A_%a.err

# Antes de la PRIMERA corrida (una sola vez, a mano, en el login node):
#   mkdir -p /scratch/jessicac/logs
#   cd $HOME/cc3d_scripts
#   python generate_hetero_adh_df.py
# Esto crea hetero_adh_df.csv. NO lo vuelvas a correr entre tareas del
# array: todas las tareas (padres e hijos) deben leer el MISMO csv.

source $HOME/miniconda3/etc/profile.d/conda.sh
conda activate cc3d_env

cd $HOME/cc3d_scripts
echo "INICIO tarea $SLURM_ARRAY_TASK_ID: $(date)"
python hetero_morphospace_array.py
echo "FIN tarea $SLURM_ARRAY_TASK_ID: $(date)"
