#!/bin/bash
# Hubbard U from linear response. One 64-core UCR node, QE 7.5.   sbatch job_ucr.slurm <set> <q1|q2>     e.g. in_u q1
#SBATCH --job-name=cub_hp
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
cd "$SLURM_SUBMIT_DIR/$1" || exit 1
[ -f "hp_$2.in" ] || { echo "usage: sbatch job_ucr.slurm <set> <q1|q2>"; exit 1; }
RUN="srun --mpi=pmix -n $SLURM_NTASKS"; NK=4; P=cub_$1
log() { echo "$(date '+%F %T') $*"; }
last() { grep "estimated scf accuracy" "$1" | tail -1 | awk '{print $5}'; }
ok() { grep -qs "JOB DONE" "$1" && awk -v a="$(last "$1")" -v m="$2" 'BEGIN { exit !(a != "" && a + 0 <= m) }'; }     # finished, and accurate enough even if conv_thr was not quite reached
log "host $(hostname), set $1, $2"
for s in "1 1e-8" "2 1e-10"; do set -- "$1" "$2" $s
  ok "scf$3.out" "$4" && { log "scf$3: already done"; continue; }
  log "scf$3"; $RUN pw.x -nk $NK -in "scf$3.in" > "scf$3.out" 2> "scf$3.err" < /dev/null
  ok "scf$3.out" "$4" || { log "STOP: scf$3 not accurate enough ($(last "scf$3.out") Ry)"; exit 1; }
done
grep "highest occupied" scf2.out | tail -1; grep -E "total magnetization|absolute magnetization" scf2.out | tail -2
awk '/highest occupied, lowest/ {g = $NF - $(NF-1)} END {exit !(g > 0.1)}' scf2.out || { log "STOP: no gap, hp.x would need the metallic treatment"; exit 1; }
log "hp $2"; $RUN hp.x -nk $NK -in "hp_$2.in" > "hp_$2.out" 2> "hp_$2.err" < /dev/null
grep -q "JOB DONE" "hp_$2.out" && [ -f "$P.Hubbard_parameters.dat" ] && cp "$P.Hubbard_parameters.dat" "U_$2.dat" && log "done" || { log "STOP: hp.x did not finish"; exit 1; }
