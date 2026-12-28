#!/bin/bash
# Cubanite, non-collinear scf with spin-orbit coupling. One 64-core UCR node, QE 7.5.   sbatch job_ucr.slurm soc_exp_a [more sets]
#SBATCH --job-name=cub_soc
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
[ $# -lt 1 ] && { echo "usage: sbatch job_ucr.slurm <set> ..."; exit 1; }
echo "host $(hostname), $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
PW="srun --mpi=pmix -n 63 pw.x"; NK=9          # 18 k-points: 9 groups of 7 cores take 2 each
case $1 in lda_pna21*) PW="srun --mpi=pmix -n 64 pw.x"; NK=8;; esac      # Pna2_1 has 24 k-points: 8 groups of 8 cores take 3 each
. ./run.sh
for n in "$@"; do one "$n" || exit 1; done
