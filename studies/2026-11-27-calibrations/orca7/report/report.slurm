#!/bin/bash
#SBATCH -J orca7rep
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --constraint=avx2
#SBATCH -t 6:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
# Full report (every part on) of the acetone series, ORCA 6.1 logs then ORCA 7.0 logs, same node,
# installed QuChemReport of /applis (12/12/2026, last check of the ORCA 6.1 vs 7.0 comparison).
# (no /usr/bin/time on the nodes: peak memory from sacct MaxRSS)
source /etc/profile.d/chemistry.sh
cd /home/mcadmin/quchemreport_qmckl_20261119/validation/orca7_20261212/report
echo "node $(hostname), quchemreport $(git -C /applis/quchemreport rev-parse --short HEAD 2>/dev/null)"
for v in v61 v70; do
    t0=$(date +%s)
    xvfb-run -a /applis/conda_envs/quchemreport/bin/python /applis/quchemreport/cli.py \
        -c acetone_$v.yaml > run_$v.log 2> run_$v.err
    echo "$v exit $? wall $(( $(date +%s) - t0 )) s"
done
