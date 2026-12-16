#!/bin/bash
# Point A1 (06/12/2026): dvb APFD/STO-3G with g09 D.01, test file for the cclib Petersson-Frisch dispersion
# model (branch dispersion-metadata, PR #1973), same geometry and style as dvb_dispersion_bp86_d2.in.
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --constraint=avx2
#SBATCH -t 0:30:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_A1/cclib_pfd/%x-%j.out
export PATH=/usr/bin:$PATH
J=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_A1/cclib_pfd
w=$(mktemp -d); cp $J/dvb_dispersion_apfd.in $w/
export g09root=/applis; set +e; source $g09root/g09/bsd/g09.profile; export GAUSS_SCRDIR=$w
cd $w && g09 < dvb_dispersion_apfd.in > dvb_dispersion_apfd.out
cp $w/dvb_dispersion_apfd.out $J/; rm -rf $w; echo "done on $(hostname)"
