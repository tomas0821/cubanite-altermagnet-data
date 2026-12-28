# Sourced by job_ucr.slurm. Needs PW (launcher and pw.x) and NK (pools).   phonons <name>   Finished displacements are skipped, so the same job can be submitted again.
log() { echo "$(date '+%F %T') $*"; }
good() { grep -qs "JOB DONE" "$1" && grep -qs "convergence has been achieved" "$1" && grep -qs "Total force" "$1"; }
left() { [ -z "$SLURM_JOB_ID" ] && { echo 999999; return; }; echo $(( $(date -d "$(scontrol show job "$SLURM_JOB_ID" | grep -o 'EndTime=[^ ]*' | cut -d= -f2)" +%s) - $(date +%s) )); }
phonons() (
  n=$1; V=cub_$n.save; cd "$n" || exit 1; bad=0; mkdir -p tmp
  if ! { good eq.out && ls save/$V/charge-density.* >/dev/null 2>&1; }; then
    [ -f eq.out ] && mv eq.out "eq.before_$SLURM_JOB_ID.out"
    log "$n eq"; $PW -nk $NK -in eq.in > eq.out 2> eq.err < /dev/null; good eq.out || { echo "STOP $n: the reference scf did not finish"; exit 1; }
    rm -f tmp/$V/wfc*; mkdir -p save && cp -r tmp/$V save/; ls save/$V/charge-density.* >/dev/null 2>&1 || { echo "STOP $n: no charge density"; exit 1; }
  fi
  for f in d???.in; do
    s=${f%.in}; good $s.out && continue
    [ "$(left)" -lt 2400 ] && { echo "STOP $n: less than 40 min left before $s, submit the same job again"; exit 1; }
    [ -f $s.out ] && mv $s.out "$s.before_$SLURM_JOB_ID.out"
    rm -rf tmp/$V tmp/cub_$n.*; mkdir -p tmp/$V && cp -r save/$V/. tmp/$V/
    log "$n $s"; $PW -nk $NK -in $f > $s.out 2> $s.err < /dev/null
    grep -qs "Cannot read rho" $s.out && echo "WARNING $s: started from atoms, not from the saved density"
    good $s.out || { bad=$((bad + 1)); echo "WARNING $s: not finished"; [ $bad -ge 3 ] && { echo "STOP $n: three failures"; exit 1; }; }
  done
  [ $bad = 0 ] && log "$n done" || { echo "$n incomplete: $bad failed"; exit 1; }
)
