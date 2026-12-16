#!/bin/bash
# F-SCI-3 / audit P4 (14/12/2026): does ORCA 7.0 print signed amplitudes with tda false? Same inputs as the ORCA 6.1
# test of 04/12 (validation/revue_complete_20261128/point_1.3/orca_rpa_print, job 61707: weights only), H2CO.
#SBATCH -J orca7-rpa
#SBATCH -p general
#SBATCH -n1
#SBATCH --mem=4G
#SBATCH --constraint=avx2
#SBATCH -t 0:30:00
#SBATCH -o %x-%j.out
export PATH=/usr/bin:$PATH LD_LIBRARY_PATH=/applis/orca7.0/lib:/applis/orca7.0:${LD_LIBRARY_PATH:-}
cd $SLURM_SUBMIT_DIR
for v in tprint printlevel5; do /applis/orca7.0/orca RPA_$v.inp > RPA_$v.out 2>&1; grep -c "ORCA TERMINATED NORMALLY" RPA_$v.out; done
printf '{\n "CIS": true,\n "CISNRoots": true\n}\n' > RPA_tprint.json.conf
/applis/orca7.0/orca_2json RPA_tprint -property > 2json_property.log 2>&1
/applis/orca7.0/orca_2json RPA_tprint > 2json.log 2>&1
ls -la
