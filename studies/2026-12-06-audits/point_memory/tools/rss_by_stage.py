"""Memory of a report over time, by stage, without changing the code (point 5, approved by Thomas Cauchy
on 10/12/2026: measure before any change).

Runs cli.py of a checkout on a YAML file, samples the resident memory (VmRSS of the process and its
children, /proc) every 0.5 s, and notes the last stage line of quchemreport.log at each sample ("Duration
of ..." lines, messages.timed, and the section headers). Writes rss.tsv (seconds, MiB, last log line) and
prints the peak with its stage, and the maximum RSS reached within each stage.

usage: python rss_by_stage.py CHECKOUT report.yaml LOG_PATH
"""
import os
import subprocess
import sys
import time

checkout, config, log_path = sys.argv[1:4]


def rss_mib(pid):
    """VmRSS of pid and of its children (MiB), 0 when gone."""
    total = 0
    pids = [pid]
    try:
        children = open(f"/proc/{pid}/task/{pid}/children").read().split()
        pids += [int(c) for c in children]
    except OSError:
        pass
    for p in pids:
        try:
            for line in open(f"/proc/{p}/status"):
                if line.startswith("VmRSS:"):
                    total += int(line.split()[1])
        except OSError:
            pass
    return total / 1024


def last_stage(path, state):
    """Last informative line of the log (Duration of / Compute : / Visualization / Report), read
    incrementally."""
    try:
        with open(path) as fd:
            fd.seek(state["pos"])
            for line in fd:
                if any(k in line for k in ("Duration of", " Compute :", "Visualization", "Report Generation",
                                           "Parsing", "Grid of step")):
                    state["line"] = line.strip()[-110:]
            state["pos"] = fd.tell()
    except OSError:
        pass
    return state["line"]


start = time.time()
proc = subprocess.Popen([sys.executable, "-W", "ignore", f"{checkout}/cli.py", "-c", config])
state = {"pos": 0, "line": "start"}
samples = []
while proc.poll() is None:
    samples.append((time.time() - start, rss_mib(proc.pid), last_stage(log_path, state)))
    time.sleep(0.5)
last_stage(log_path, state)
with open("rss.tsv", "w") as fd:
    for t, m, s in samples:
        fd.write(f"{t:.1f}\t{m:.0f}\t{s}\n")
peak = max(samples, key=lambda x: x[1]) if samples else (0, 0, "")
print(f"exit {proc.returncode}; {time.time() - start:.0f} s; peak sampled RSS {peak[1]:.0f} MiB at {peak[0]:.0f} s, after: {peak[2]}")
by_stage = {}
for t, m, s in samples:
    by_stage[s] = max(by_stage.get(s, 0), m)
for s, m in sorted(by_stage.items(), key=lambda kv: -kv[1])[:15]:
    print(f"  {m:8.0f} MiB  after: {s}")
