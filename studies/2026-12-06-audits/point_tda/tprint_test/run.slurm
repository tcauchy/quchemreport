#!/bin/bash
#SBATCH -J tda-tprint
#SBATCH -o %x-%j.out
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
# Point TDA/ORCA (14/12/2026): what ORCA 7.0 prints with tprint 1e-6, 1e-8, 1e-10 (h2co, PBE0/def2-SVP, TDA).
export PATH=/usr/bin:$PATH   # system OpenMPI before any conda MPICH (ORCA calls mpirun)
cd /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_tda/tprint_test
echo "node $(hostname)"
for t in 1e-6 1e-8 1e-10; do
  SECONDS=0
  LD_LIBRARY_PATH=/applis/orca7.0/lib:/applis/orca7.0:${LD_LIBRARY_PATH:-} /applis/orca7.0/orca TD_tprint$t.inp > TD_tprint$t.out 2>&1
  echo "tprint $t: $(grep -c 'ORCA TERMINATED NORMALLY' TD_tprint$t.out) normal, $SECONDS s, $(stat -c %s TD_tprint$t.out) bytes"
done
