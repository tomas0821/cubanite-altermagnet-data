#!/bin/bash
# Cubanite side checks. One Kabré dribe node, QE 7.2.   sbatch job_kabre.slurm <set> [<set> ...]
#SBATCH --job-name=cub_checks
#SBATCH --partition=dribe
#SBATCH --nodes=1
#SBATCH --ntasks=36
#SBATCH --mem=200000
#SBATCH --time=1-00:00:00
#SBATCH --output=slurm_%x_%j.out
module purge
module load quantum-espresso/7.2-oneAPI-2021.1-parallel
export OMP_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR" || exit 1
[ $# -lt 1 ] && { echo "usage: sbatch job_kabre.slurm <set> ..."; exit 1; }
echo "host $(hostname), $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
# srun --mpi=pmi2, not the module's own launcher (that one needs libslurm.so.34, missing on dribe)
PW="srun --mpi=pmi2 -n $SLURM_NTASKS pw.x"; SCRATCH=yes
. ./run.sh
checks "$@"
