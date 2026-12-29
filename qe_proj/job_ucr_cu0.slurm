#!/bin/bash
# Cubanite, finding F022: PBE+U with U on Fe only (6 eV), measured Pcmn, mesh through (0.35, 0.35, 0), then its orbital projections.   sbatch job_ucr_cu0.slurm   (in cubanite_proj)
#SBATCH --job-name=cub_cu0
#SBATCH --partition=mpi
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH --output=slurm_%x_%j.out
module purge
module load intel/2024.2.1 2>/dev/null
module load qe/7.5-cpu
export OMP_NUM_THREADS=1
echo "host $(hostname)"
PW="srun --mpi=pmix -n $SLURM_NTASKS pw.x"
cd "$SLURM_SUBMIT_DIR/../cubanite_hse" || exit 1
. ./run.sh
one nc_pbeu_cu0_peak 8 || exit 1
cd "$SLURM_SUBMIT_DIR" || exit 1
s=pbeu_cu0; t=$(date +%s); srun --mpi=pmix -n "$SLURM_NTASKS" projwfc.x -nk 4 -in $s.in > $s.out 2> $s.err < /dev/null
grep -qs "JOB DONE" $s.out && log "$s projections done in $(( $(date +%s) - t )) s" || { echo "WARNING $s: not finished, see $s.out"; exit 1; }
