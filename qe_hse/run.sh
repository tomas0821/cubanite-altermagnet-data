# Sourced by job_ucr.slurm. Needs PW (launcher and pw.x).   Finished sets are skipped. The denser HSE mesh starts only if 1.5 times its predicted time fits in what is left.
log() { echo "$(date '+%F %T') $*"; }
good() { grep -qs "JOB DONE" "$1" && grep -qs "convergence has been achieved" "$1" && { ! grep -qs "EXX-fraction\|EXX: now go back" "$1" || grep -qs "EXX self-consistency reached" "$1"; }; }
left() { [ -z "$SLURM_JOB_ID" ] && { echo ${LEFT:-999999}; return; }; echo $(( $(date -d "$(scontrol show job "$SLURM_JOB_ID" | grep -o 'EndTime=[^ ]*' | cut -d= -f2)" +%s) - $(date +%s) )); }
nks() { grep -m1 "number of k points" "$1" | sed 's/.*points= *\([0-9]*\).*/\1/'; }
one() ( n=$1; nk=$2; cd "$n" || exit 1; good scf.out && { log "$n already done"; exit 0; }
  [ -f scf.out ] && mv scf.out "scf.before_$SLURM_JOB_ID.out"; mkdir -p tmp; sed -i "s/^ *max_seconds *=.*/   max_seconds = $(( $(left) - 1800 ))/" scf.in
  log "$n"; s=$(date +%s); $PW -nk "$nk" -in scf.in > scf.out 2> scf.err < /dev/null; echo $(( $(date +%s) - s )) > seconds; good scf.out && log "$n done in $(cat seconds) s" || { echo "WARNING $n: not converged, see $n/scf.out"; exit 1; } )
all() {
  one nc_pbeu_m1 4; one paw_pbeu_m1 4; one nc_pbe_m1 4; one nc_hse_m1 4 || { echo "STOP: HSE on the first mesh did not finish, no denser mesh"; return 1; }
  one nc_pbeu_m2 8 || return 1
  need=$(( $(cat nc_hse_m1/seconds) * $(nks nc_pbeu_m2/scf.out) / $(nks nc_pbeu_m1/scf.out) * 3 / 2 )); log "denser HSE mesh: allow $need s, left $(left) s"
  [ "$need" -lt $(( $(left) - 1800 )) ] && one nc_hse_m2 8 || echo "denser HSE mesh not run or not finished"
  log "all done"
}
