#!/bin/bash
# F-SCI-3 (14/12/2026): is the sign disagreement of R(length) and R(velocity) a TDA effect? ORCA 6.1 full
# TD-DFT (tda false) and Gaussian 09 D.01 TDA, camphor and HCFClBr, same level and geometry as tests/data.
#SBATCH -J fsci3-calcs
#SBATCH -p general
#SBATCH -n4
#SBATCH --mem=12G
#SBATCH --constraint=avx2
#SBATCH -t 3:00:00
#SBATCH -o %x-%j.out
D=$SLURM_SUBMIT_DIR; W=$(mktemp -d /tmp/fsci3_XXXXXX); echo "node $(hostname), work $W"
export PATH=/usr/bin:$PATH
( export g09root=/applis; source $g09root/g09/bsd/g09.profile; export GAUSS_SCRDIR=$W; cp $D/g09/*.inp $W/; cd $W && for f in *.inp; do g09 $f < /dev/null; cp ${f%.inp}.log $D/g09/; done )
for f in $D/g09/*.log; do grep -q "Normal termination" $f && echo "g09 $(basename $f) ok" || echo "WARNING g09 $(basename $f)"; done
mkdir -p $W/orca6; cp $D/orca6/*.inp $D/orca6/*.xyz $W/orca6/
for f in $D/orca6/*.inp; do j=$(basename $f .inp)
  (cd $W/orca6 && LD_LIBRARY_PATH=/applis/orca6.1/lib:${LD_LIBRARY_PATH:-} /applis/orca6.1/bin/orca $j.inp > $j.out 2>&1 < /dev/null); cp $W/orca6/$j.out $D/orca6/
  grep -q "ORCA TERMINATED NORMALLY" $D/orca6/$j.out && echo "orca6 $j ok" || echo "WARNING orca6 $j"
done
rm -rf $W; echo done
