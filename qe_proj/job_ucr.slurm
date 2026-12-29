#!/bin/bash
# Cubanite: orbital character of the split bands (finding F021). projwfc.x on the wave functions of nc_pbeu_peak and nc_hse_peak.   sbatch job_ucr.slurm
#SBATCH --job-name=cub_proj
#SBATCH --partition=mpi
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --output=slurm_%x_%j.out
module purge
module load intel/2024.2.1 2>/dev/null
module load qe/7.5-cpu
export OMP_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR" || exit 1
for s in pbeu hse; do
  t=$(date +%s); srun --mpi=pmix -n "$SLURM_NTASKS" projwfc.x -nk 4 -in $s.in > $s.out 2> $s.err < /dev/null
  grep -qs "JOB DONE" $s.out && echo "$s done in $(( $(date +%s) - t )) s" || echo "WARNING $s: not finished, see $s.out"
done
