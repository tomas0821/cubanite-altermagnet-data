#!/bin/bash
# Cubanite: relax one structure, then repeat the splitting test on it. One Kabré dribe node (36 cores), QE 7.2.
#   cd qe_relax_split && sbatch job_kabre.slurm pcmn relax          (then look at pcmn/relax.out)
#   sbatch job_kabre.slurm pcmn split                               (checks the structure, scf, bands)
#   sbatch job_kabre.slurm pcmn relax split                         (both in one job)
# 8 h partition: sbatch -p dribe-debug -t 8:00:00 job_kabre.slurm ... ; submit it again until the relaxation has converged.
#SBATCH --job-name=cub_relax
#SBATCH --partition=dribe
#SBATCH --nodes=1
#SBATCH --ntasks=36
#SBATCH --mem=200000
#SBATCH --time=2-12:00:00
#SBATCH --output=slurm_%x_%j.out
module purge
module load quantum-espresso/7.2-oneAPI-2021.1-parallel
export OMP_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR" || exit 1
[ $# -lt 2 ] && { echo "usage: sbatch job_kabre.slurm <pcmn|pna21|pcmn_fix|pna21_fix> <relax|split> ..."; exit 1; }
command -v python3 >/dev/null || PATH=$PATH:/usr/bin; command -v python3 >/dev/null || { echo "STOP: no python3 on this node"; exit 1; }
echo "host $(hostname), $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
# srun --mpi=pmi2, not the module's own launcher (that one needs libslurm.so.34, missing on dribe)
PW="srun --mpi=pmi2 -n $SLURM_NTASKS pw.x"; NK_RELAX=4; NK_SPLIT=4; SCRATCH=yes
. ./steps.sh
steps "$@"
