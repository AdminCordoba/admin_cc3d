#!/bin/bash
##########################################################################
# Benchmark A — barrido de num_processors, un solo nodo, sin array.      #
# REVISAR ANTES DE USAR:                                                 #
#   - <partition_name>: correr `sinfo` en el headnode                    #
#   - --cpus-per-task=16: confirmado via `scontrol show node n00X`       #
#     (CoresPerSocket=8, ThreadsPerCore=2 -> 16 CPUs logicas por nodo,   #
#     el maximo que Slurm puede darte en un nodo de este cluster)        #
##########################################################################
#SBATCH --job-name=cc3d_bench_nproc
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --output=/scratch/jessicac/logs/%x_%j.out
#SBATCH --error=/scratch/jessicac/logs/%x_%j.err

# Requiere que hetero_adh_df.csv ya exista (generate_hetero_adh_df.py).

source $HOME/miniconda3/etc/profile.d/conda.sh
conda activate cc3d_env

cd $HOME/cc3d_scripts
echo "Nodo: $(hostname), nucleos disponibles: $(nproc)"
echo "INICIO: $(date)"
python benchmark_num_processors.py
echo "FIN: $(date)"
