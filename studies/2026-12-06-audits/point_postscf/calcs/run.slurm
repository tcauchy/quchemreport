#!/bin/bash
# F-SCI-2 / F-ENG-1 probe logs (14/12/2026): H2O def2-SVP, geometry of tests/data/*/postscf. HF with Gaussian 09,
# ORCA 6.1 and 7.0; MP2, RI-MP2, CCSD(T), B2PLYP with ORCA 7.0 (default ORCA of the cluster since 11/12).
#SBATCH -J postscf-probe
#SBATCH -p general
#SBATCH -n4
#SBATCH --mem=8G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o %x-%j.out
D=$SLURM_SUBMIT_DIR; W=$(mktemp -d /tmp/postscf_XXXXXX); echo "node $(hostname), work $W"
export PATH=/usr/bin:$PATH
( export g09root=/applis; source $g09root/g09/bsd/g09.profile; export GAUSS_SCRDIR=$W; cp $D/g09/HF.inp $W/; cd $W && g09 HF.inp < /dev/null; cp $W/HF.log $D/g09/ )
grep -q "Normal termination" $D/g09/HF.log && echo "g09 HF ok" || echo "WARNING g09 HF"
for v in orca6 orca7; do
  if [ $v = orca6 ]; then EXE=/applis/orca6.1/bin/orca; LIB=/applis/orca6.1/lib; else EXE=/applis/orca7.0/orca; LIB=/applis/orca7.0/lib:/applis/orca7.0; fi
  for f in $D/$v/*.inp; do j=$(basename $f .inp); mkdir -p $W/$v; cp $f $W/$v/
    (cd $W/$v && LD_LIBRARY_PATH=$LIB:${LD_LIBRARY_PATH:-} $EXE $j.inp > $j.out 2>&1 < /dev/null); cp $W/$v/$j.out $D/$v/
    grep -q "ORCA TERMINATED NORMALLY" $D/$v/$j.out && echo "$v $j ok" || echo "WARNING $v $j"
  done
done
rm -rf $W; echo done
