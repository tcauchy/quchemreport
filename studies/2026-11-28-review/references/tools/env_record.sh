#!/bin/bash
# Record the environment of a run: usage env_record.sh REPO > env.txt
REPO=$1; PY=/applis/conda_envs/quchemreport/bin/python
echo "date: $(date -Is)"; echo "host: $(hostname)"; echo "slurm job: ${SLURM_JOB_ID:-none}"
echo "cpu: $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2) x $(nproc) visible"
for v in OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS SLURM_CPUS_PER_TASK PYTHONPATH; do echo "$v=${!v}"; done
echo "quchemreport: $(git -C $REPO rev-parse HEAD) ($(git -C $REPO status --short --untracked-files=no | wc -l) modified tracked files)"
CC=$(readlink -f /applis/conda_envs/quchemreport/lib/python3.12/site-packages/cclib)
echo "cclib: $CC $(git -C $CC rev-parse HEAD 2>/dev/null || git -C /applis/cclib rev-parse HEAD)"
$PY - <<'P'
import importlib, platform
print("python:", platform.python_version())
for m in ("numpy", "scipy", "qmckl", "trexio", "vtk", "mayavi", "rdkit", "PIL", "matplotlib", "pylatex", "pydantic", "cclib"):
    try:
        mod = importlib.import_module(m); print(f"{m}: {getattr(mod, '__version__', getattr(mod, 'VERSION', '?'))}")
    except Exception as e:
        print(f"{m}: not importable ({type(e).__name__})")
import numpy; numpy.show_config()
P
echo "povray: $(/applis/conda_envs/quchemreport/bin/povray --version 2>&1 | head -1)"
echo "--- conda list --explicit --md5"; /home/mcadmin/anaconda3/bin/conda list -p /applis/conda_envs/quchemreport --explicit --md5 2>/dev/null || echo "(conda not found)"
