#!/bin/bash
# Python stack at the SIGILL of a report on a node without AVX2 (faulthandler, written to a file).
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
J=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/avx2
W=/home/mcadmin/quchemreport_wt_avx2diag
hostname
T=$(mktemp -d); cd $T
python - <<PY
import sys, yaml; sys.path.insert(0, "$W")
from tests.helpers import report_config
cfg = report_config([{"path": "gaussian/h2co/OPT.log", "type": "opt", "reference": True}], "gaussian",
                    **{"output.include.wavefunction.MO_analysis.MO_diagrams": False})
cfg["output"]["output_path"] = "$T/output"
yaml.safe_dump(cfg, open("report.yaml", "w"), sort_keys=False)
PY
PYTHONPATH=$W PYTHONFAULTHANDLER=1 xvfb-run -a python -X faulthandler $W/cli.py -c report.yaml > $J/report_cn08.log 2>&1
echo "report rc=$?"
grep -n -B2 -A40 "Fatal Python error" $J/report_cn08.log | grep -v "^.*Extension modules" | head -60
# with a display, does importing mayavi.mlab abort?
xvfb-run -a python -c "import mayavi.mlab; print('mlab import ok')"; echo "mlab under xvfb rc=$?"
