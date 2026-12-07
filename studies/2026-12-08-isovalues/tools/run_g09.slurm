#!/bin/bash
# usage: sbatch --array=0-6 run_g09.slurm   (one molecule per task, jobs of its jobs.txt in order)
#SBATCH -J iso-g09
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=14G
#SBATCH --constraint=avx2
#SBATCH -t 48:00:00
#SBATCH -o /home/mcadmin/etude_isovaleurs_20261207/new_calculations/%x-%A_%a.out
MOLS=(ferrocene pushpull_n1 pushpull_n2 pushpull_n3 pushpull_n4 pushpull_n6 pushpull_n8)
M=${MOLS[$SLURM_ARRAY_TASK_ID]}
D=/home/mcadmin/etude_isovaleurs_20261207/new_calculations/$M
export g09root=/applis; source $g09root/g09/bsd/g09.profile
W=$(mktemp -d /tmp/iso_g09_XXXXXX); export GAUSS_SCRDIR=$W; cp "$D"/*.inp "$W"/
echo "$M on $(hostname), work $W"; SECONDS=0
grep -v '^#' "$D/jobs.txt" | while read -r job from; do
    [ -n "$from" ] && cp "$W/$from.chk" "$W/$job.chk"
    (cd "$W" && g09 "$job.inp" < /dev/null)
    cp "$W/$job.log" "$D/"
    grep -q "Normal termination" "$D/$job.log" && echo "$job ok ($SECONDS s)" || echo "WARNING: $job did not end normally"
done
cp "$W"/*.chk "$D/" 2>/dev/null; rm -rf "$W"; echo "done in $SECONDS s"
