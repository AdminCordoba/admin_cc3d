#!/bin/bash
#SBATCH --job-name=cc3d_homo_children
#SBATCH --partition=debug
#SBATCH --array=0-124%9
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --output=/scratch/jessicac/logs/%x_%A_%a.out
#SBATCH --error=/scratch/jessicac/logs/%x_%A_%a.err

source $HOME/miniconda3/etc/profile.d/conda.sh
conda activate cc3d_env

cd $HOME/cc3d_scripts
echo "INICIO tarea $SLURM_ARRAY_TASK_ID: $(date)"
python homo_morphospace_array.py children
echo "FIN tarea $SLURM_ARRAY_TASK_ID: $(date)"

