# Peak memory of the NTO pictures (audit point E1, before commit 2)

Tool: tools/memory.slurm (make_config.py + peak_memory.py: getrusage of the child, maximum resident
set). Case camphor_g09 of tests/snapshot.py with the grid reductions of a user's report (2 and 1),
pictures 300 px, 4 threads. Grid 281 x 268 x 268 = 20.2 M points, 154.0 MiB per full array.

| Code | NTO | Pairs drawn | Peak RSS | Time | Job, node |
|---|---|---|---|---|---|
| 9e549c1 (worktree 2d5e4e1) | off | 0 | 7978 MiB | 639 s | 62337, gn01 |
| 9e549c1 (worktree 2d5e4e1) | on | 4 | 8291 MiB | 696 s | 62338, gn03 |

Current code: the NTO pictures add 313 MiB to the peak (one pair at a time while drawing). The peak
itself (8 GiB) comes from the other stages. Expected after commit 2 (grids of the 4 pairs held
together, reduced grid 141 x 134 x 134 = 2.53 M points, 19.3 MiB per orbital): about 4 x 2 x 19.3 =
155 MiB more held at once, only if held when the peak occurs; to be measured on the commit.

## Time of the NTO grids alone (tools/time_nto.py, job 62352, cn04, efeef9e, 09/12/2026)

camphor_g09, NTO on, reductions 2 and 1, 4 threads; orbitals_on_grid.nto_pair called twice per pair.

| Pair | 1st evaluation | 2nd evaluation | Drawing (viz_MO) | Identical | Points | MiB returned (2 orbitals + 3 axes) |
|---|---|---|---|---|---|---|
| 1 | 5.18 s | 4.67 s | 2.82 s | yes | 2 531 796 | 96.6 |
| 2 | 4.49 s | 4.58 s | 3.19 s | yes | 2 531 796 | 96.6 |
| 3 | 4.81 s | 4.51 s | 3.76 s | yes | 2 531 796 | 96.6 |
| 4 | 3.27 s | 3.18 s | 2.63 s | yes | 2 531 796 | 96.6 |

Sum: 17.7 s + 16.9 s (recomputation) + 12.4 s drawing; whole report 833 s (with the extra
evaluations). Recomputing a pair gives the same arrays, bit for bit.

Comparison for commit 2: computing twice costs about 4.2 s per pair (2 % of this report with 4
pairs; about 2 min at the maximum of 30 pairs); holding the grids costs 38.6 MiB per pair (values
only, 1.2 GiB at 30 pairs, more for a larger molecule).

## [6]helicene (validation/calculs_20261127/selection/helicene6.log, Thomas's question, 09/12/2026)

PBE0/6-31G(d), 42 atoms, 422 basis functions; opt + TD 40 singlets + TD 20 triplets; selection
"relevant", reductions 2 and 1, pictures 300 px, 4 threads. Grid 375 x 361 x 268 = 36.3 M points,
276.8 MiB per full array; NTO grid (reduction 2) 4 559 752 points, 34.8 MiB per orbital.

Time (tools/time_nto.py, job 62368, gn02, efeef9e; "10 modified" in its header = the 12 regenerated
snapshot files of 62353 in that worktree at that time, tests only, no code):
20 NTO pairs; first evaluation 4.90-5.10 s per pair (sum 98.7 s), second 4.89-6.01 s (sum 101.0 s),
all 20 identical bit for bit; drawing 2.3-3.7 s per pair (sum 51.5 s); whole report 5126 s (with the
extra evaluations). Recomputation: about 100 s, 2 % of the report.
Holding the grids instead: 20 pairs x 69.6 MiB = 1.36 GiB.

### Cross-check of the node (10/12/2026): 2 x 2 table, [6]helicene, efeef9e (NTO grids not held)

| NTO | cn02 | gn03 |
|---|---:|---:|
| off | 32 364 MiB (62365) | 43 977 MiB (62383) |
| on (20 pairs) | 39 274 MiB (62384) | 41 618 MiB (62366) |

NTO on minus off: +6 910 MiB on cn02, -2 359 MiB on gn03. Same node, same input: off varies by
11.6 GiB between nodes, and the NTO effect changes sign. The peak RSS of this case is therefore not
reproducible to within several GiB from one run to the next (node, thread timing, allocator: not
established), and one run per configuration cannot resolve the NTO cost: the 1.36 GiB of commit 2
(20 pairs held) is below that spread. The earlier reading "the 9.2 GiB gap is the node, not NTO"
(09/12) is not confirmed: the expected ~32 GiB for on/cn02 came out at 39.3 GiB. The E3 finding
stands: the peak is 32-44 GiB even without NTO.
