#!/bin/bash
#SBATCH -J d3_orca_sp
#SBATCH -o %x-%j.out
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH --exclude=gn03
#SBATCH -t 1:00:00
# D3 study (reference roles, 20/12/2026): why OPT_FREQ.out and FREQ.out of ORCA 7 acetone differ by 5.06e-5 Eh
# at the same geometry. ORCA calls mpirun from the PATH: system OpenMPI first.
export PATH=/usr/bin:$PATH
cd /home/mcadmin/quchemreport_qmckl_20261119/studies/2026-12-20-reference-tolerance/orca_sp || exit 1
echo "node $(hostname)"
for j in SP_normal SP_tight SP_verytight SP_normal_thresh SP_tight_thresh_normal; do
  LD_LIBRARY_PATH=/applis/orca7.0/lib:/applis/orca7.0:${LD_LIBRARY_PATH:-} /applis/orca7.0/orca $j.inp > $j.out 2>&1
  printf '%s\t%s\t%s\n' $j "$(grep -c 'ORCA TERMINATED NORMALLY' $j.out)" "$(grep 'FINAL SINGLE POINT ENERGY' $j.out | tail -1)"
  grep "Exchange energy change after final integration" $j.out
done
