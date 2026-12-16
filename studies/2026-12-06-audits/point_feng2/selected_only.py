"""F-ENG-2 check, part 2: in every case, the excited states whose ES_densities became None are exactly the states
not selected, and every selected state keeps its densities. Reference: snapshot values of the worktree (before);
run: runs_0ec9d8a/<case>/values.json.gz (after)."""
import gzip, json, sys
ref_root, run_root = sys.argv[1], sys.argv[2]
import os
for case in sorted(os.listdir(f"{ref_root}/tests/snapshots")):
    ref = json.load(gzip.open(f"{ref_root}/tests/snapshots/{case}/values.json.gz"))["computed_data"]["derived"]["excited_states"]
    new = json.load(gzip.open(f"{run_root}/{case}/values.json.gz"))["computed_data"]["derived"]["excited_states"]
    problems, dropped = [], 0
    for i, (a, b) in enumerate(zip(ref["ES_densities"], new["ES_densities"])):
        if a is None and b is None:
            continue
        sel = set(new["selected_indices"][i] or [])
        assert sel == set(ref["selected_indices"][i] or []), (case, i, "selection changed")
        for k, (x, y) in enumerate(zip(a, b)):
            if k in sel and (x is None) != (y is None):
                problems.append(f"log {i} selected S{k+1}: {x is None} -> {y is None}")
            if k not in sel and y is not None:
                problems.append(f"log {i} non-selected S{k+1} still computed")
            if k not in sel and x is not None and y is None:
                dropped += 1
    print(f"{case}: {dropped} non-selected states no longer computed; " + ("; ".join(problems) or "every selected state kept"))
