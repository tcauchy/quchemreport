# Point 5: memory by stage, helicene6 (runs of 10-11/12/2026, read 11/12/2026)

Same checkout (77b4fe5, 0 modified), same YAML (helicene6.log: opt + two TD blocks, NTO off,
max_selected_states 15, grid 375 x 361 x 268 = 36.3 M points, 276.8 MiB per float64 array),
tools/rss_by_stage.py (VmRSS of the process and its children every 0.5 s, last log stage).

| job | node | time | peak sampled RSS | stage of the peak |
|---|---|---:|---:|---|
| 62708 | cn04 | 7442 s | 40 779 MiB | excited states, second TD block |
| 62709 | gn03 | 11 361 s | 17 592 MiB | excited states, first TD block |

## The gn03 run is not a measurement

gn03 was swapping during the run, so VmRSS (resident pages only, swap not counted) fell and rose
(5-17 GiB, see rss.tsv) and the run took 53 % longer. At reading time (11/12, ~10 h):
gn03 91 of 93 GiB used, 58 GiB of swap used; cn04 24 GiB used, 1 GiB of swap.
Cause on the cluster side: slurm.conf has SelectTypeParameters=CR_Core and TaskPlugin=task/affinity,
so --mem is neither reserved nor enforced (scontrol: AllocMem=0 on every node). Jobs running on gn03
during 62709: five of another user at 59-60 GB each, plus ours at 60 GB, on a 95 000 MB node.
This also explains the spread of the earlier single runs on gn03 (62383: 43 977 MiB; point_E1/MEMORY.md):
the measurements of a node shared with large jobs are not comparable. Rule for the next measurements:
a node with free memory at the start and during the run (free -g logged), and VmSwap sampled with VmRSS.

## The cn04 run (valid; cn04 swap 1 GiB)

From rss.tsv, maximum per 5-minute window:
- grid created at 23:51:54; first TD block 23:51:53 -> 01:07:46 (76 min): RSS grows steadily from ~1 to
  ~29 GiB, about 6 GiB per 1000 s, never falling back: per-state grids kept, none released.
- second TD block 01:07:46 -> 01:49:05 (41 min): 29 -> 40.8 GiB (peak).
- after the computations: 33-36 GiB held through the pictures and the report (the grids stay in
  computed_data); 16.5 GiB at the very end.
So the peak is the sum of everything kept on the full grid for the selected states of both TD blocks,
not a transient of one step. It is the E3 finding of 10/12 (helicene peak 32-44 GiB even without NTO),
now measured by stage on a node without memory pressure.

## What this asks of E3 (to present, nothing changed)
- grid stored once (already measured: 21-24 identical copies of X, Y, Z = 30-40 % of the stored arrays);
- per state, only what later stages read (pictures and iso-values: reduced grid; full grid only for the
  numbers, then released);
- a measured target before coding, with the same tool, on a free node.

## Cluster finding for Thomas (administration, not quchemreport)
Memory is not a consumable resource in Slurm here: jobs asking 59-60 GB are placed together on a
95 GB node, which then swaps (gn03, 11/12: 58 GiB of swap). Enabling it would be
SelectTypeParameters=CR_Core_Memory (+ RealMemory per node, a DefMemPerCPU) and, to enforce,
TaskPlugin=task/cgroup,task/affinity with ConstrainRAMSpace=yes in cgroup.conf; deployed by ansible
(tag slurm_conf). Consequence to weigh: jobs without --mem would get the default, and the
already-oversubscribed jobs would wait.
