#!/bin/bash
# Finding F-SCI-4 (16/12/2026): are the ions used for I, A and the Fukui functions spin contaminated? In tests/data, B3LYP, <S**2> of
# the doublet ions is 0.7509 to 0.7596 (ideal 0.75): no contaminated case. trans-butadiene cation and anion, UHF (contamination
# expected, to be measured) and UB3LYP, vertical single points at the geometry of the neutral molecule optimized with the same method.
# usage: sbatch butadiene.slurm   (from this folder)
#SBATCH -J fsci4-calc
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH -t 1:00:00
#SBATCH -o %x-%j.out
D=$SLURM_SUBMIT_DIR
W=$(mktemp -d /tmp/fsci4_XXXXXX)
export g09root=/applis; source $g09root/g09/bsd/g09.profile; export GAUSS_SCRDIR=$W
echo "node $(hostname), work $W"; cd "$W" || exit 1
K="gfinput iop(6/7=3)"
for m in HF B3LYP; do
  cat > ${m}_OPT.inp <<I
%chk=$m.chk
%nproc=2
%mem=2GB
#P $m/6-31G* opt $K

trans-butadiene, neutral

0 1
C   0.6080   1.7450   0.0000
C   0.6080   0.4000   0.0000
C  -0.6080  -0.4000   0.0000
C  -0.6080  -1.7450   0.0000
H   1.5400   2.3000   0.0000
H  -0.3200   2.3000   0.0000
H   1.5500  -0.1450   0.0000
H  -1.5500   0.1450   0.0000
H  -1.5400  -2.3000   0.0000
H   0.3200  -2.3000   0.0000

I
  for ion in "plus 1" "minus -1"; do set -- $ion
  cat > ${m}_SP$1.inp <<I
%chk=$m.chk
%nproc=2
%mem=2GB
#P $m/6-31G* geom=checkpoint $K

trans-butadiene, ion of charge $2, geometry of the neutral molecule

$2 2

I
  done
  for job in ${m}_OPT ${m}_SPplus ${m}_SPminus; do
    g09 $job.inp < /dev/null; cp $job.inp $job.log "$D/"
    grep -q "Normal termination" $job.log && echo "$job ok: $(grep -a 'SCF Done' $job.log | tail -1 | tr -s ' ') $(grep -a 'before annihilation' $job.log | tail -1 | tr -s ' ')" || echo "WARNING: $job did not end normally"
  done
done
rm -rf "${W:?}"
