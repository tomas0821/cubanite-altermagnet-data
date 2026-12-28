# Sourced by job_ucr.slurm. Needs PW (launcher and pw.x) and NK.   Finished sets are skipped; an unfinished scf.out is kept under another name.
log() { echo "$(date '+%F %T') $*"; }
good() { grep -qs "JOB DONE" "$1" && grep -qs "convergence has been achieved" "$1"; }
left() { echo $(( $(date -d "$(scontrol show job "$SLURM_JOB_ID" | grep -o 'EndTime=[^ ]*' | cut -d= -f2)" +%s) - $(date +%s) )); }
one() ( n=$1; cd "$n" || exit 1; good scf.out && { log "$n already done"; exit 0; }
  [ -f scf.out ] && mv scf.out "scf.before_$SLURM_JOB_ID.out"; mkdir -p tmp; sed -i "s/^ *max_seconds *=.*/   max_seconds = $(( $(left) - 1800 ))/" scf.in
  log "$n start"; s=$(date +%s); $PW -nk "$NK" -in scf.in > scf.out 2> scf.err < /dev/null; echo $(( $(date +%s) - s )) > seconds
  good scf.out && log "$n done in $(cat seconds) s" || { log "STOP $n: not converged, see $n/scf.out"; exit 1; } )
