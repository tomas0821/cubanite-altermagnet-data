# Shared by job_kabre.slurm and job_ucr.slurm (sourced, not run). Needs: PW (launcher and pw.x), NK_RELAX, NK_SPLIT, SCRATCH (yes: wavefunctions in the node's /tmp).
# steps <name> <relax|split> ...     Finished steps are skipped, so the same job can be submitted again after a time limit.
rho() { ls "$1"/charge-density.* >/dev/null 2>&1; }          # without a saved density the bands step silently starts from free atoms (658537, 2026-12-25)
left() { echo $(( $(date -d "$(scontrol show job "$SLURM_JOB_ID" | grep -o 'EndTime=[^ ]*' | cut -d= -f2)" +%s) - $(date +%s) )); }      # seconds of wall time left
log() { echo "$(date '+%F %T') $*"; }
pw() { $PW -nk "$1" -in "$2.in" > "$2.out" 2> "$2.err" < /dev/null; }
steps() {
  local n=$1; shift; local V=cub_$n.save
  ( cd "$n" || exit 1
    if [ "$SCRATCH" = yes ]; then S=/tmp/cub_${SLURM_JOB_ID}_$n; mkdir -p "$S" && rm -rf tmp && ln -s "$S" tmp || exit 1; trap 'rm -rf "$S" tmp' EXIT; echo "node scratch free: $(df -h /tmp | awk 'NR==2{print $4}')"; else mkdir -p tmp; fi
    for step in "$@"; do case $step in
      relax)
        if grep -qs "bfgs converged in" relax.out && grep -qs "End final coordinates" relax.out; then log "$n relax: already converged"; continue; fi
        [ -f relax.out ] && { python3 ../after_relax.py restart "$n" || exit 1; }
        sed -i "s/^ *max_seconds *=.*/   max_seconds = $(( $(left) - 2400 ))/" relax.in      # stop cleanly: one force and stress evaluation takes well over 10 minutes and is not interrupted
        log "$n relax"; pw "$NK_RELAX" relax; rm -rf tmp/cub_"$n".*
        grep -qs "bfgs converged in" relax.out || { echo "STOP $n: not converged yet, see $n/relax.out. If it hit the time limit, submit the same job again: it continues from the last geometry"; exit 1; }
        log "$n relax done";;
      split)
        [ scf.in -nt relax.out ] || python3 ../after_relax.py split "$n" || { echo "STOP $n: the relaxed structure failed a check, see $n/relaxed.txt"; exit 1; }
        if ! { grep -qs "convergence has been achieved" scf.out && grep -qs "JOB DONE" scf.out && rho save/$V; }; then
          [ "$(left)" -lt 14400 ] && { echo "STOP $n: less than 4 h left, submit the same job again for the scf and bands"; exit 1; }
          [ -f scf.out ] && mv scf.out "scf.before_$SLURM_JOB_ID.out"
          log "$n scf"; pw "$NK_SPLIT" scf
          grep -qs "convergence has been achieved" scf.out && grep -qs "JOB DONE" scf.out || { echo "STOP $n: the scf did not finish, see $n/scf.out"; exit 1; }
          rm -f tmp/$V/wfc*; mkdir -p save && cp -r tmp/$V save/
        fi
        rho save/$V || { echo "STOP $n: the scf left no charge density"; exit 1; }
        mkdir -p tmp/$V && cp -r save/$V/. tmp/$V/
        if [ ! -f bands.xml ]; then
          log "$n bands"; pw "$NK_SPLIT" bands & p=$!
          while kill -0 $p 2>/dev/null; do sleep 5; grep -qs "Band Structure Calculation" bands.out && break; done
          grep -qs "Cannot read rho" bands.out && { kill $p; echo "STOP $n: the bands step did not read the scf density"; exit 1; }
          wait $p; grep -qs "JOB DONE" bands.out && cp "tmp/$V/data-file-schema.xml" bands.xml
        fi
        [ -f bands.xml ] && log "$n split done" || { echo "STOP $n: no bands"; exit 1; };;
      *) echo "unknown step $step"; exit 1;;
    esac; done ) || echo "$n incomplete"
}
