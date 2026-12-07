#!/bin/bash
# Picture boards of the iso-value rules (08/12/2026): sbatch --array=0-6 board.slurm
# rule T: BOARD_RULES=fixedA,T BOARD_DIR=boards_T sbatch --export=ALL -o .../boards_T/%x-%A_%a.out --array=0-6 board.slurm
#SBATCH -J iso-board
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --constraint=avx2
#SBATCH -t 4:00:00
#SBATCH -o /home/mcadmin/etude_isovaleurs_20261207/boards/%x-%A_%a.out
S=/home/mcadmin/etude_isovaleurs_20261207
N=$S/new_calculations/measures
MO="img-log1-MO-homo.png img-log1-MO-lumo.png"
case $SLURM_ARRAY_TASK_ID in
  0) C=h2co_g09;    CFG=h2co_g09; PICS="img-log1-MO-lumo+1.png img-fukui-f_minus.png img-log3-TDEN-S1.png img-log3-EDD-S1.png" ;;
  1) C=pushpull_n1; CFG=$N/$C/report.yaml; PICS="$MO img-log3-EDD-S1.png img-log3-TDEN-S1.png img-fukui-f_plus.png img-dual_descriptor.png" ;;
  2) C=pushpull_n8; CFG=$N/$C/report.yaml; PICS="$MO img-log3-EDD-S1.png img-log3-TDEN-S1.png img-fukui-f_plus.png img-dual_descriptor.png" ;;
  3) C=ferrocene;   CFG=$N/$C/report.yaml; PICS="$MO img-log3-EDD-S1.png img-fukui-f_minus.png" ;;
  4) C=camphor_orca; CFG=camphor_orca; PICS="img-log1-MO-lumo+1.png img-log1-MO-homo.png img-log2-TDEN-S3.png img-log2-EDD-S3.png" ;;
  5) C=azulene_g09; CFG=azulene_g09; PICS="img-log1-MO-homo.png img-log3-NTO-S5-pair1-MO-electron.png img-log3-TDEN-S5.png img-log3-EDD-S5.png" ;;
  6) C=acetone_orca; CFG=acetone_orca; PICS="img-log1-MO-lumo+1.png img-log1-MO-homo.png" ;;
esac
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
D=$S/${BOARD_DIR:-boards}/$C; rm -rf "$D"; mkdir -p "$D"; cd "$D" || exit 1
echo "case $C, code $(cat $S/code/COMMIT), $(hostname)"
SECONDS=0
xvfb-run -a python -W ignore $S/tools/board_run.py "$CFG" "$D" "$C" $PICS > "$D/console.txt" 2>&1
echo "exit $? in $SECONDS s; $(wc -l < $D/board/board.jsonl) rule lines; $(ls $D/board/*__*.png | wc -l) pictures"
