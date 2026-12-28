#!/bin/bash
# Cubanite, non-collinear scf with spin-orbit coupling. One 64-core UCR node, QE 7.5.   sbatch job_dense.slurm a   (axis; starts from the density of lda_exp_<axis>)
#SBATCH --job-name=cub_soc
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
cd "$SLURM_SUBMIT_DIR" || exit 1
[ $# -lt 1 ] && { echo "usage: sbatch job_ucr.slurm <set> ..."; exit 1; }
echo "host $(hostname), $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
PW="srun --mpi=pmix -n 64 pw.x"; NK=8          # about 56 k-points: 8 groups of 8 cores
. ./run.sh
x=$1; n=lda_k646_$x; F=lda_exp_$x/tmp/cub_lda_exp_$x.save; T=$n/tmp/cub_$n.save
grep -qs "JOB DONE" lda_exp_$x/scf.out && [ -s $F/charge-density.dat ] && [ -s $F/occup.txt ] || { echo "STOP $n: no finished density from lda_exp_$x"; exit 1; }
mkdir -p $T && cp $F/charge-density.dat $F/occup.txt $F/data-file-schema.xml $T/ || exit 1
one "$n"; r=$?
grep -qs "The initial density is read from file" $n/scf.out || echo "WARNING $n: did not start from the saved density"
exit $r
