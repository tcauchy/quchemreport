import json, sys
def load(p):
    d={}
    for l in open(p):
        r=json.loads(l); d[(r["file"], r.get("step"))]=r
    return d
o=load(sys.argv[1]); n=load(sys.argv[2])
REMOVED={("molecule","chirality"),("molecule","atoms_valence"),("molecule","can"),("molecule","connectivity","bond_orders")}
IGNORE=set(map(tuple,json.loads(sys.argv[3]))) if len(sys.argv)>3 else set()
for k,r in o.items():
    if "error" in r: print("error in both?", k, r["error"][:100], "| new:", n[k].get("error","OK")[:100])
def flat(d,p=()):
    if isinstance(d,dict):
        for k,v in d.items(): yield from flat(v,p+(k,))
    else: yield p,d
same=0; diffs={}
for k in o:
    if "error" in o[k]: continue
    a=dict(flat(o[k]["model"])); b=dict(flat(n[k]["model"]))
    bad=[p for p in set(a)|set(b) if p not in REMOVED|IGNORE and a.get(p)!=b.get(p)]
    if bad: diffs[k]=[(p,str(a.get(p))[:60],str(b.get(p))[:60]) for p in bad]
    else: same+=1
print("models", len(o), "errors", sum('error' in r for r in o.values()), "identical except removed fields:", same)
for k,v in diffs.items(): print(k, v[:4])
