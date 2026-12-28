#!/bin/bash
# Cubanite: relax one structure, then repeat the splitting test on it. One UCR node (64 cores), QE 7.5. No measured time for cubanite here.
#   cd qe_relax_split && sbatch job_ucr.slurm pcmn relax ; sbatch job_ucr.slurm pcmn split ; or both steps in one job
# shared_64 takes exactly 64 tasks and at most 24 h; submit the same job again to continue. Do not compare its energies with Kabré's (other QE version).
#SBATCH --job-name=cub_relax
#SBATCH --partition=shared_64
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
[ $# -lt 2 ] && { echo "usage: sbatch job_ucr.slurm <pcmn|pna21|pcmn_fix|pna21_fix> <relax|split> ..."; exit 1; }
command -v python3 >/dev/null || PATH=$PATH:/usr/bin; command -v python3 >/dev/null || { echo "STOP: no python3 on this node"; exit 1; }
echo "host $(hostname), $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
PW="srun --mpi=pmix -n $SLURM_NTASKS pw.x"; NK_RELAX=4; NK_SPLIT=8; SCRATCH=no
. ./steps.sh
steps "$@"
