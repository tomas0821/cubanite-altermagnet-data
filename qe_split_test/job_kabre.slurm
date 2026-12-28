#!/bin/bash
# Cubanite splitting test on one Kabré dribe node (36 cores, 512 GB, 3 days): scf, then bands, for each set named. Finished steps are skipped.
#   cd qe_split_test && sbatch job_kabre.slurm u0       (first: the cheapest answer)
#   sbatch job_kabre.slurm fe45cu8 ; sbatch job_kabre.slurm fe6cu8      (one node each, can run side by side)
# Launch with srun --mpi=pmi2, not the module's own launcher: that one needs libslurm.so.34, missing on dribe and nukwa. The srun form worked
# on nukwa (658319, 2026-12-24) and is NOT yet tested on dribe; if it fails it stops within seconds. On kura use: -p kura -n 40
#SBATCH --job-name=cub_split
#SBATCH --partition=dribe
#SBATCH --nodes=1
#SBATCH --ntasks=36
#SBATCH --mem=200000
#SBATCH --time=24:00:00
#SBATCH --output=slurm_%x_%j.out
module purge
module load quantum-espresso/7.2-oneAPI-2021.1-parallel
export OMP_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR" || exit 1
[ $# -eq 0 ] && { echo "usage: sbatch job_kabre.slurm <u0|fe45cu8|fe6cu8> ..."; exit 1; }
echo "host $(hostname), $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
# The scf saves its charge density; without it the bands step silently starts from free atoms, so both steps are checked (658537, 2026-12-25).
rho() { ls "$1"/charge-density.* >/dev/null 2>&1; }
for s in "$@"; do
  ( cd "$s" || exit 1; V=cub_$s.save
    S=/tmp/cub_${SLURM_JOB_ID}_$s; mkdir -p "$S" && rm -rf tmp && ln -s "$S" tmp || exit 1; trap 'rm -rf "$S" tmp' EXIT      # wavefunctions stay on the node, never on /work
    echo "node scratch free: $(df -h /tmp | awk 'NR==2{print $4}')"
    if ! { grep -qs "convergence has been achieved" scf.out && grep -qs "JOB DONE" scf.out && rho save/$V; }; then
      [ -f scf.out ] && mv scf.out "scf.before_$SLURM_JOB_ID.out"
      echo "$(date '+%F %T') $s scf"; srun --mpi=pmi2 -n "$SLURM_NTASKS" pw.x -nk 4 -in scf.in > scf.out 2> scf.err < /dev/null
      grep -qs "convergence has been achieved" scf.out || { echo "STOP $s: scf did not converge, see $s/scf.out"; exit 1; }
      rm -f tmp/$V/wfc*; mkdir -p save && cp -r tmp/$V save/
    fi
    rho save/$V || { echo "STOP $s: the scf left no charge density"; exit 1; }
    mkdir -p tmp/$V && cp -r save/$V/. tmp/$V/
    if [ ! -f bands.xml ]; then
      echo "$(date '+%F %T') $s bands"; srun --mpi=pmi2 -n "$SLURM_NTASKS" pw.x -nk 4 -in bands.in > bands.out 2> bands.err < /dev/null & p=$!
      while kill -0 $p 2>/dev/null; do sleep 5; grep -qs "Band Structure Calculation" bands.out && break; done
      grep -qs "Cannot read rho" bands.out && { kill $p; echo "STOP $s: the bands step did not read the scf density"; exit 1; }
      wait $p; grep -qs "JOB DONE" bands.out && cp "tmp/$V/data-file-schema.xml" bands.xml
    fi
    [ -f bands.xml ] && echo "$(date '+%F %T') $s done" ) || echo "$s incomplete"
done
