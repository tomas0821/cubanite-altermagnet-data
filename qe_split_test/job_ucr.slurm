#!/bin/bash
# Cubanite splitting test on one UCR node: scf, then bands, for each set in order. Finished steps are skipped, so it can be resubmitted.
#   cd qe_split_test && sbatch job_ucr.slurm            (all three sets)
#   sbatch job_ucr.slurm u0                             (only the first, the cheapest answer)
# shared_64 takes exactly 64 tasks. For 32 cores: sbatch -p shared -n 32 job_ucr.slurm
#SBATCH --job-name=cub_split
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
[ $# -eq 0 ] && set -- u0 fe45cu8 fe6cu8
# The scf saves its charge density; without it the bands step silently starts from free atoms, so both steps are checked (658537, 2026-12-25).
rho() { ls "$1"/charge-density.* >/dev/null 2>&1; }
for s in "$@"; do
  ( cd "$s" || exit 1; V=cub_$s.save
    mkdir -p tmp
    if ! { grep -qs "convergence has been achieved" scf.out && grep -qs "JOB DONE" scf.out && rho save/$V; }; then
      [ -f scf.out ] && mv scf.out "scf.before_$SLURM_JOB_ID.out"
      echo "$(date '+%F %T') $s scf"; srun --mpi=pmix -n "$SLURM_NTASKS" pw.x -nk 8 -in scf.in > scf.out 2> scf.err < /dev/null
      grep -qs "convergence has been achieved" scf.out || { echo "STOP $s: scf did not converge, see $s/scf.out"; exit 1; }
      rm -f tmp/$V/wfc*; mkdir -p save && cp -r tmp/$V save/
    fi
    rho save/$V || { echo "STOP $s: the scf left no charge density"; exit 1; }
    mkdir -p tmp/$V && cp -r save/$V/. tmp/$V/
    if [ ! -f bands.xml ]; then
      echo "$(date '+%F %T') $s bands"; srun --mpi=pmix -n "$SLURM_NTASKS" pw.x -nk 8 -in bands.in > bands.out 2> bands.err < /dev/null & p=$!
      while kill -0 $p 2>/dev/null; do sleep 5; grep -qs "Band Structure Calculation" bands.out && break; done
      grep -qs "Cannot read rho" bands.out && { kill $p; echo "STOP $s: the bands step did not read the scf density"; exit 1; }
      wait $p; grep -qs "JOB DONE" bands.out && cp "tmp/$V/data-file-schema.xml" bands.xml
    fi
    [ -f bands.xml ] && echo "$(date '+%F %T') $s done" ) || echo "$s incomplete"
done
