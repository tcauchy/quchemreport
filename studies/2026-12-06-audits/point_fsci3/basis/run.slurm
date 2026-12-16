#!/bin/bash
# F-SCI-3 basis series (14/12/2026), ORCA 6.1, full TD-DFT; one input per array task.
#SBATCH -J fsci3-basis
#SBATCH -p general
#SBATCH -n4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 8:00:00
#SBATCH -o %x-%A_%a.out
D=$SLURM_SUBMIT_DIR; export PATH=/usr/bin:$PATH
I=($(ls $D/*.inp)); f=${I[$SLURM_ARRAY_TASK_ID]}; j=$(basename $f .inp)
W=$(mktemp -d /tmp/fsci3b_XXXXXX); cp $f $D/*.xyz $W/; cd $W
LD_LIBRARY_PATH=/applis/orca6.1/lib:${LD_LIBRARY_PATH:-} /applis/orca6.1/bin/orca $j.inp > $j.out 2>&1 < /dev/null
cp $j.out $D/; grep -q "ORCA TERMINATED NORMALLY" $D/$j.out && echo "$j ok on $(hostname)" || echo "WARNING $j"; rm -rf $W
