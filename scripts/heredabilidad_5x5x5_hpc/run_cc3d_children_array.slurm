#!/bin/bash
##########################################################################
# CC3D — heredabilidad, heterogeneidad: HIJOS F1 (hetero_morphospace_f1) #
# Una tarea del array = una fila de hetero_adh_df = 100 simulaciones     #
# Puede correr en paralelo con run_cc3d_parents_array.slurm: los hijos   #
# solo dependen de hetero_adh_df.csv y checkerboard_2alleles.csv, no de  #
# los resultados de los padres.                                         #
# REVISAR ANTES DE USAR:                                                 #
#   - <partition_name>: correr `sinfo` en el headnode                    #
#   - --array=0-N%K : N = len(hetero_adh_df)-1 (1250 filas -> 0-1249)    #
#   - --time        : tiempo para 100 simulaciones, con margen           #
##########################################################################
#SBATCH --job-name=cc3d_hetero_children
#SBATCH --partition=debug
#SBATCH --array=0-1249%6
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --output=/scratch/jessicac/logs/%x_%A_%a.out
#SBATCH --error=/scratch/jessicac/logs/%x_%A_%a.err

# Requiere que hetero_adh_df.csv ya exista (ver run_cc3d_parents_array.slurm).

source $HOME/miniconda3/etc/profile.d/conda.sh
conda activate cc3d_env

cd $HOME/cc3d_scripts
echo "INICIO tarea $SLURM_ARRAY_TASK_ID: $(date)"
python hetero_morphospace_f1_array.py
echo "FIN tarea $SLURM_ARRAY_TASK_ID: $(date)"
