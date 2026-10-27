#!/bin/bash
#SBATCH --job-name=conover_5x5x5
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/jessicac/conover_5x5x5/logs/%x_%j.out
#SBATCH --error=/scratch/jessicac/conover_5x5x5/logs/%x_%j.err

# ============================== CONFIG ==============================
CONDA_BASE="CAMBIAR_ESTO"          # se rellena solo con el comando sed del paso 5
CONDA_ENV="r_stats"
R_SCRIPT="$HOME/conover_scripts/Conover_samemean_birthdeath_5x5x5_hpc.r"
# ====================================================================

source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate "${CONDA_ENV}"

export OMP_NUM_THREADS=1            # evita que librerias internas abran hilos extra

echo "Nodo: $(hostname) | cpus: ${SLURM_CPUS_PER_TASK} | inicio: $(date)"
Rscript "${R_SCRIPT}"
echo "Fin: $(date)"
