#!/bin/bash
# Cubanite, bands with spin-orbit coupling on the saved density of lda_k646_a, then the spin of every state. One 64-core UCR node, QE 7.5.   sbatch job_bands.slurm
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
echo "host $(hostname), $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
n=lda_bands_a; F=lda_k646_a/tmp/cub_lda_k646_a.save; T=$n/tmp/cub_$n.save
grep -qs "JOB DONE" lda_k646_a/scf.out && [ -s $F/charge-density.dat ] && [ -s $F/occup.txt ] || { echo "STOP: no finished density from lda_k646_a"; exit 1; }
[ -f $n/bands.out ] && { echo "STOP: $n/bands.out exists"; exit 1; }
mkdir -p $T && cp $F/charge-density.dat $F/occup.txt $F/data-file-schema.xml $T/ && cd $n || exit 1
echo "$(date '+%F %T') bands start"; srun --mpi=pmix -n 64 pw.x -nk 8 -in bands.in > bands.out 2> bands.err < /dev/null
grep -qs "JOB DONE" bands.out && cp tmp/cub_$n.save/data-file-schema.xml bands.xml || { echo "STOP: the band run did not finish"; exit 1; }
echo "$(date '+%F %T') spins start"; srun --mpi=pmix -n 64 bands.x -in spin.in > spin.out 2> spin.err < /dev/null
grep -qs "JOB DONE" spin.out && ls spin.dat* && echo "$(date '+%F %T') done" || { echo "STOP: bands.x failed; the wavefunctions are still in $n/tmp"; exit 1; }
