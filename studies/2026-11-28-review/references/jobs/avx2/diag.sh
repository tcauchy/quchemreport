#!/bin/bash
# Which library of the quchemreport env dies with SIGILL on a node without AVX2?
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
hostname; grep -o -w -m1 avx2 /proc/cpuinfo || echo "no avx2"
cd /tmp
for m in numpy scipy matplotlib rdkit.Chem cclib pydantic yaml pylatex vtk mayavi.mlab qmckl trexio sklearn; do
  python -c "import $m" >/dev/null 2>&1; echo "import $m -> rc=$?"
done
python -c "import numpy as np; a=np.random.rand(300,300); print('numpy matmul ok', float((a@a).sum())>0)"; echo "matmul rc=$?"
python -c "import numpy; numpy.show_config()" 2>&1 | grep -i -A3 "blas\|simd" | head -20
# full report with the Python stack at the crash
cd /home/mcadmin/quchemreport_wt_avx2diag
PYTHONFAULTHANDLER=1 timeout 600 xvfb-run -a python -X faulthandler -c "
import sys; sys.path.insert(0,'.')
from tests.helpers import run_report
r = run_report([{'path':'gaussian/h2co/OPT.log','type':'opt','reference':True}], **{'output.include.wavefunction.MO_analysis.MO_diagrams': False})
print('returncode', r.returncode); print(r.output[-4000:])
"
