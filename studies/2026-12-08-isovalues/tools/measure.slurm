#!/bin/bash
# usage: sbatch --array=0-7 measure.slurm          (existing logs, one case per task)
#        sbatch --array=0-6 measure.slurm new      (new calculations, same order as run_g09.slurm)
#SBATCH -J iso-measure
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --constraint=avx2
#SBATCH -t 4:00:00
#SBATCH -o /home/mcadmin/etude_isovaleurs_20261207/existing_logs/%x-%A_%a.out
CASES=(h2co_g09 hcfclbr_g09 o2_g09 camphor_g09 camphor_orca acetone_orca biphenyl_g09 azulene_g09)
[ "$1" = new ] && CASES=(ferrocene pushpull_n1 pushpull_n2 pushpull_n3 pushpull_n4 pushpull_n6 pushpull_n8)
OUTDIR=existing_logs; [ "$1" = new ] && OUTDIR=new_calculations/measures
C=${CASES[$SLURM_ARRAY_TASK_ID]}
S=/home/mcadmin/etude_isovaleurs_20261207
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
D=$S/$OUTDIR/$C; rm -rf "$D"; mkdir -p "$D"; cd "$D" || exit 1
echo "case $C, code $(cat $S/code/COMMIT), $(hostname)"
SECONDS=0
xvfb-run -a python -W ignore $S/tools/measure_run.py "$C" "$D" "$C" > "$D/console.txt" 2>&1
echo "exit $? in $SECONDS s; $(wc -l < $D/measures.jsonl) pictures measured"
