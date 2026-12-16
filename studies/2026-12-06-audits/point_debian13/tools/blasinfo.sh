export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH LC_ALL=C
hostname; lscpu | grep -i 'model name'
python -I -c "import numpy, threadpoolctl; print(numpy.__version__, [(d.get('internal_api'), d.get('version'), d.get('architecture'), d.get('threading_layer')) for d in threadpoolctl.threadpool_info()])"
