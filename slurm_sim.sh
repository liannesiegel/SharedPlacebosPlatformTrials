#!/bin/bash

#SBATCH --job-name=TICO_sim
#SBATCH --nodes=1
#SBATCH --mem=2500M
#SBATCH --tasks-per-node=1
#SBATCH --time=04:00:00
#SBATCH --array=0-1999
#SBATCH --mail-type=ALL

date
main_path= #set directory
cd $main_path

module load R/4.4.0-openblas-rocky8
export seed=$((123 + ${SLURM_ARRAY_TASK_ID} * 10))
export task_id=${SLURM_ARRAY_TASK_ID}
echo ${seed}
echo ${task_id}

Rscript simple_design_v2.R

echo ${seed}
echo ${task_id}