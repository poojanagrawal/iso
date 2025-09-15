#!/bin/bash

#SBATCH --job-name=iso

#SBATCH --partition=carlrlab

#SBATCH --nodes=1

#SBATCH --ntasks-per-node=1

#SBATCH --chdir=/proj/rodriguezlab/users/poojan/iso

#SBATCH --output=/proj/rodriguezlab/users/poojan/iso/slurm_eep.out

#SBATCH --time=1:00:00

#SBATCH --mem-per-cpu=10GB

#SBATCH --mail-type=END,FAIL

#SBATCH --mail-user=poojanagrawal7@gmail.com


echo $SLURM_JOB_ID

echo $SLURM_JOB_NAME

echo $SLURM_SUBMIT_DIR

cd $SLURM_SUBMIT_DIR

module load anaconda
source /proj/rodriguezlab/projects/MESA/set_mesa_env.sh

./run_iso.py 


#run iso
#./make_eep inputs/posydon_mesa.in > log_make_eep.txt
