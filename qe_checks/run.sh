# Shared by job_kabre.slurm and job_ucr.slurm (sourced, not run). Needs PW (launcher and pw.x), SCRATCH (yes: wavefunctions in the node's /tmp).
# checks <set> ...   Runs relax.in, or scf.in and then bands.in if there is one. Finished steps are skipped, so the same job can be submitted again.
log() { echo "$(date '+%F %T') $*"; }
good() { grep -qs "JOB DONE" "$1" && ! grep -qs "convergence NOT achieved" "$1"; }
one() ( # one set, in its own subshell
  n=$1; V=cub_$n.save; cd "$n" || exit 1; NK=8; case $n in p_*|v_*|x_*) NK=4;; esac
  if [ "$SCRATCH" = yes ]; then S=/tmp/cub_${SLURM_JOB_ID}_$n; mkdir -p "$S" && rm -rf tmp && ln -s "$S" tmp || exit 1; trap 'rm -rf "$S" tmp' EXIT; else mkdir -p tmp; fi
  if [ -f relax.in ]; then
    good relax.out && { log "$n relax: already done"; exit 0; }
    [ -f relax.out ] && mv relax.out "relax.before_$SLURM_JOB_ID.out"
    log "$n relax"; $PW -nk $NK -in relax.in > relax.out 2> relax.err < /dev/null; grep -qs "bfgs converged in" relax.out && log "$n relax done" || { echo "STOP $n: relaxation not converged"; exit 1; }; exit 0
  fi
  if ! { good scf.out && { [ ! -f bands.in ] || ls save/$V/charge-density.* >/dev/null 2>&1; }; }; then
    [ -f scf.out ] && mv scf.out "scf.before_$SLURM_JOB_ID.out"
    log "$n scf"; $PW -nk $NK -in scf.in > scf.out 2> scf.err < /dev/null; good scf.out || { echo "STOP $n: the scf did not finish"; exit 1; }
    if [ -f bands.in ]; then rm -f tmp/$V/wfc*; mkdir -p save && cp -r tmp/$V save/; ls save/$V/charge-density.* >/dev/null 2>&1 || { echo "STOP $n: no charge density"; exit 1; }; fi
  fi
  if [ -f bands.in ] && [ ! -f bands.xml ]; then
    mkdir -p tmp/$V && cp -r save/$V/. tmp/$V/; log "$n bands"; $PW -nk $NK -in bands.in > bands.out 2> bands.err < /dev/null
    grep -qs "Cannot read rho" bands.out && { echo "STOP $n: the bands step did not read the scf density"; exit 1; }
    good bands.out && cp "tmp/$V/data-file-schema.xml" bands.xml || { echo "STOP $n: no bands"; exit 1; }
  fi
  log "$n done"
)
checks() { for n in "$@"; do one "$n" || echo "$n incomplete"; done; }
