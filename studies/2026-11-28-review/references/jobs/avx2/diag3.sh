#!/bin/bash
# Full output (faulthandler stack) of a report on a node without AVX2.
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1 PYTHONFAULTHANDLER=1
J=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/avx2
cd /home/mcadmin/quchemreport_wt_avx2diag; hostname
xvfb-run -a python - <<PY
from tests.helpers import run_report
r = run_report([{"path": "gaussian/h2co/OPT.log", "type": "opt", "reference": True}],
               **{"output.include.wavefunction.MO_analysis.MO_diagrams": False})
open("$J/report_cn08.log", "w").write(r.output)
print("returncode", r.returncode)
PY
grep -n -A30 "Fatal Python error" $J/report_cn08.log | grep -v "Extension modules" | head -45
