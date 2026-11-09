#!/bin/bash
##########################################################################
# CC3D — job array: una simulación (una fila de hetero_adh_df) por tarea #
# REVISAR ANTES DE USAR:                                                #
#   - <partition_name>: correr `sinfo` en el headnode                   #
#   - --array=0-N%K : N = len(hetero_adh_df)-1, K = tareas simultáneas  #
#   - --time        : tiempo por UNA simulación, con margen (ver guía)  #
##########################################################################
#SBATCH --job-name=cc3d_hetero
#SBATCH --partition=debug
#SBATCH --array=0-12499%6
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/scratch/jessicac/logs/%x_%A_%a.out
#SBATCH --error=/scratch/jessicac/logs/%x_%A_%a.err

# Antes de la primera corrida, asegúrate de que existan:
#   mkdir -p /scratch/jessicac/logs /scratch/jessicac/same_mean_test/5x5x5

source $HOME/miniconda3/etc/profile.d/conda.sh
conda activate cc3d_env

cd $HOME/cc3d_scripts
echo "INICIO: $(date)"
python hetero_morphospace_array.py
echo "FIN: $(date)"
