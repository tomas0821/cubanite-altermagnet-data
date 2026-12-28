#!/bin/bash
# Cubanite, Gamma phonons by finite displacements. One 64-core UCR node, QE 7.5.   sbatch job_ucr.slurm <pna21_fix|pcmn_fix>
#SBATCH --job-name=cub_ph
#SBATCH --partition=mpi
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=slurm_%x_%j.out
module purge
module load intel/2024.2.1 2>/dev/null
module load qe/7.5-cpu
export OMP_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR" || exit 1
[ $# -lt 1 ] && { echo "usage: sbatch job_ucr.slurm <name>"; exit 1; }
echo "host $(hostname), $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
PW="srun --mpi=pmix -n $SLURM_NTASKS pw.x"; NK=4
. ./run.sh
for n in "$@"; do phonons "$n"; done
