#!/bin/bash
##########################################################################
# Benchmark B — efecto de la concurrencia (%K) sobre el tiempo/simulacion #
#                                                                          #
# Se manda varias veces cambiando --array y un RUN_TAG por linea de       #
# comandos, por ejemplo:                                                  #
#   sbatch --array=0-5%6   run_benchmark_concurrency.slurm k6             #
#   sbatch --array=0-8%9   run_benchmark_concurrency.slurm k9             #
#   sbatch --array=0-11%12 run_benchmark_concurrency.slurm k12            #
#                                                                          #
# REVISAR ANTES DE USAR:                                                  #
#   - <partition_name>: correr `sinfo` en el headnode                     #
#   - Ajusta los valores de arriba segun `nproc --all` en n002-n004       #
##########################################################################
#SBATCH --job-name=cc3d_bench_conc
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/scratch/jessicac/logs/%x_%A_%a.out
#SBATCH --error=/scratch/jessicac/logs/%x_%A_%a.err

# Requiere que hetero_adh_df.csv ya exista (generate_hetero_adh_df.py).

export RUN_TAG="${1:-default}"

source $HOME/miniconda3/etc/profile.d/conda.sh
conda activate cc3d_env

cd $HOME/cc3d_scripts
echo "Nodo: $(hostname), tarea: $SLURM_ARRAY_TASK_ID, run_tag: $RUN_TAG"
python benchmark_single_task.py
