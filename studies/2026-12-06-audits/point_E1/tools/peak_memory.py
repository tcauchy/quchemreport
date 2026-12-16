"""Run cli.py of a checkout on a YAML file and print the peak resident memory of the run
(maximum resident set size of the child process, getrusage, KiB on Linux).

usage: python peak_memory.py CHECKOUT report.yaml
"""
import resource
import subprocess
import sys
import time

checkout, config = sys.argv[1:3]
start = time.time()
status = subprocess.call([sys.executable, "-W", "ignore", f"{checkout}/cli.py", "-c", config])
peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
print(f"exit {status}; peak RSS {peak / 1024:.0f} MiB; {time.time() - start:.0f} s")
