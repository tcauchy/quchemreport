"""F-ENG-2 measurement (14/12/2026): wall time and peak memory of one command and its whole process tree.

Samples VmRSS and VmSwap of the process and all its descendants every 0.5 s (/proc), the same quantity as
point_memory/tools/rss_by_stage.py (which only followed direct children), with swap so that a node under
memory pressure is seen (point_memory FINDINGS: gn03 swapping made VmRSS fall).

usage: python sample_rss.py OUT.tsv -- command args...
prints: exit status, seconds, peak RSS (MiB), peak RSS + swap (MiB)
"""
import subprocess
import sys
import time

out, cmd = sys.argv[1], sys.argv[sys.argv.index("--") + 1:]


def tree(pid):
    pids, todo = [], [pid]
    while todo:
        p = todo.pop()
        pids.append(p)
        try:
            for task in open(f"/proc/{p}/task/{p}/children").read().split():
                todo.append(int(task))
        except OSError:
            pass
    return pids


def memory(pid):
    rss = swap = 0
    for p in tree(pid):
        try:
            for line in open(f"/proc/{p}/status"):
                if line.startswith("VmRSS:"):
                    rss += int(line.split()[1])
                elif line.startswith("VmSwap:"):
                    swap += int(line.split()[1])
        except OSError:
            pass
    return rss / 1024, swap / 1024


start = time.time()
proc = subprocess.Popen(cmd)
samples = []
while proc.poll() is None:
    rss, swap = memory(proc.pid)
    samples.append((time.time() - start, rss, swap))
    time.sleep(0.5)
elapsed = time.time() - start
with open(out, "w") as fd:
    for t, r, s in samples:
        fd.write(f"{t:.1f}\t{r:.0f}\t{s:.0f}\n")
print(f"exit {proc.returncode}; {elapsed:.0f} s; peak RSS {max((r for _, r, _ in samples), default=0):.0f} MiB; "
      f"peak RSS+swap {max((r + s for _, r, s in samples), default=0):.0f} MiB")
