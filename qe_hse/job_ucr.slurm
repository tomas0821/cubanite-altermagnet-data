#!/bin/bash
# Cubanite, HSE06 check of the splitting. One 64-core UCR node, QE 7.5.   sbatch job_ucr.slurm [set ...]   (no set: the Pcmn series; NK=8 before sbatch: 8 k-point pools instead of 4)
#SBATCH --job-name=cub_hse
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
echo "host $(hostname), $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
PW="srun --mpi=pmix -n $SLURM_NTASKS pw.x"
. ./run.sh
[ $# -eq 0 ] && { all; exit; }
for n in "$@"; do one "$n" "${NK:-4}" || exit 1; done
log "all done"
