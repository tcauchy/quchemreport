"""Analysis of results_*.jsonl and mesh/*.npz (mep_topology.py), without recomputing the MEP.

1. Tolerance for equivalent extrema: |Delta V| between extrema of the same kind whose nearest
   atoms are in the same symmetry class of the molecular graph, against different classes.
2. Group persistence: topological prominence where the merge of two equivalent extrema (same
   kind, same atom class, |Delta V| <= TOL) does not end either of them; a group ends when it
   meets a stronger, non-equivalent extremum.
3. Comparison with the current criterion (shell prominence >= 0.5 kcal/mol): number of extrema
   or groups reported, and the cases where the criteria disagree.
Usage: analyse.py [TOL_kcal]  -> analyse.txt"""
import glob, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mep_topology import neighbours

HERE = os.path.dirname(os.path.abspath(__file__))
KCAL = 627.5094740631
TOL = float(sys.argv[1]) if len(sys.argv) > 1 else 0.3
THRESHOLD = 0.5
records = [json.loads(l) for f in sorted(glob.glob(os.path.join(HERE, "results_*.jsonl"))) for l in open(f) if l.strip()]
records = [r for r in records if "error" not in r]
lines = []
say = lambda *a: lines.append(" ".join(str(x) for x in a))


def groups_of(extrema, tol):
    """Group index of each extremum: same kind, same atom class, values within tol (chained)."""
    gid = list(range(len(extrema)))
    def find(a):
        while gid[a] != a:
            a = gid[a]
        return a
    for i, a in enumerate(extrema):
        for j in range(i):
            b = extrema[j]
            if a["kind"] == b["kind"] and a["atom_class"] == b["atom_class"] and abs(a["value"] - b["value"]) <= tol:
                gid[find(i)] = find(j)
    return [find(i) for i in range(len(extrema))]


def group_persistence(values, indptr, indices, sign, group_of_vertex):
    """As mep_topology.persistence, but a component born at a vertex of a group does not end when
    it meets a component born at a vertex of the same group: it joins it. Returns {vertex: prominence}
    for the vertices of group_of_vertex (members of a group share the prominence of the group)."""
    order = np.argsort(-sign * values, kind="stable")
    parent = np.full(len(values), -1, dtype=np.int64)
    birth = {}
    def find(a):
        root = a
        while parent[root] != root:
            root = parent[root]
        while parent[a] != root:
            parent[a], a = root, parent[a]
        return root
    ended = {}
    for v in order:
        parent[v] = v
        birth[v] = v
        for u in indices[indptr[v]:indptr[v + 1]]:
            if parent[u] < 0:
                continue
            ru, rv = find(u), find(v)
            if ru == rv:
                continue
            bu, bv = birth[ru], birth[rv]
            older, younger = (ru, rv) if sign * values[bu] >= sign * values[bv] else (rv, ru)
            dying = birth[younger]
            gy, go = group_of_vertex.get(dying), group_of_vertex.get(birth[older])
            if dying != v and not (gy is not None and gy == go):
                ended[dying] = float(sign * (values[dying] - values[v]))
            parent[younger] = older
    last = values[order[-1]]
    for root in {find(v) for v in range(len(values))}:
        ended.setdefault(birth[root], float(sign * (values[birth[root]] - last)))
    out = {}
    for vertex, g in group_of_vertex.items():
        members = [w for w, h in group_of_vertex.items() if h == g]
        out[vertex] = max(ended.get(w, 0.0) for w in members)
    return out


# 1. Tolerance
same, other = [], []
for r in records:
    ex = r["extrema"]
    for i in range(len(ex)):
        for j in range(i):
            if ex[i]["kind"] != ex[j]["kind"]:
                continue
            d = abs(ex[i]["value"] - ex[j]["value"])
            (same if ex[i]["atom_class"] == ex[j]["atom_class"] else other).append(d)
same, other = np.array(same), np.array(other)
say(f"{len(records)} logs, {sum(len(r['extrema']) for r in records)} extrema (current detection, no threshold)")
say("|Delta V| (kcal/mol) between extrema of the same kind:")
for name, d in (("same atom class", same), ("different classes", other)):
    say(f"  {name}: n = {len(d)}, " + ", ".join(f"<= {t}: {np.mean(d <= t):.1%}" for t in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0)))
say("  same class, quantiles:", np.round(np.quantile(same, [0.25, 0.5, 0.75, 0.9]), 3) if len(same) else "-")

# 2-3. Criteria
counts = {"shell >= 0.5 (current)": 0, "topological >= 0.5": 0, "group topological >= 0.5": 0, "groups reported": 0}
disagree = []
table = []
for r in records:
    mesh = np.load(os.path.join(HERE, r["mesh"]))
    values = mesh["values"].astype(float)
    indptr, indices = neighbours(len(values), mesh["triangles"])
    ex = r["extrema"]
    g = groups_of(ex, TOL)
    gp = {}
    for kind, sign in (("min", -1.0), ("max", 1.0)):
        members = {e["vertex"]: g[k] for k, e in enumerate(ex) if e["kind"] == kind}
        gp.update({(kind, v): p * KCAL for v, p in group_persistence(values, indptr, indices, sign, members).items()})
    shell_keep = [e["shell_prominence"] is None or e["shell_prominence"] >= THRESHOLD for e in ex]
    topo_keep = [e["topo_prominence"] >= THRESHOLD for e in ex]
    group_keep = [gp[(e["kind"], e["vertex"])] >= THRESHOLD for e in ex]
    for k, e in enumerate(ex):
        table.append({"log": r["log"], "charge": r["charge"], "natoms": r["natoms"], "kind": e["kind"],
                      "value": e["value"], "atom_Z": e["atom_Z"], "shell": e["shell_prominence"],
                      "topo": e["topo_prominence"], "group_topo": gp[(e["kind"], e["vertex"])],
                      "group_size": sum(1 for h in g if h == g[k]), "group": g[k]})
    counts["shell >= 0.5 (current)"] += sum(shell_keep)
    counts["topological >= 0.5"] += sum(topo_keep)
    counts["group topological >= 0.5"] += sum(group_keep)
    counts["groups reported"] += len({g[k] for k in range(len(ex)) if group_keep[k]})
    for k, e in enumerate(ex):
        if shell_keep[k] != group_keep[k]:
            disagree.append((r["log"], e["kind"], round(e["value"], 2), e["atom_Z"], round(e["shell_prominence"] or 0, 2),
                             round(e["topo_prominence"], 2), round(gp[(e["kind"], e["vertex"])], 2), shell_keep[k]))
say(f"\nReported (TOL = {TOL} kcal/mol, threshold {THRESHOLD} kcal/mol):")
for k, v in counts.items():
    say(f"  {k}: {v}")
say(f"\nExtrema where the current and the group criteria disagree: {len(disagree)}")
say("  (log, kind, V, Z of nearest atom, shell prom., topo prom., group prom., kept by the current criterion)")
for d in disagree[:80]:
    say("  ", *d)
open(os.path.join(HERE, f"analyse_{TOL}.txt"), "w").write("\n".join(lines) + "\n")
json.dump(table, open(os.path.join(HERE, f"extrema_{TOL}.json"), "w"))
print("\n".join(lines[:40]))
