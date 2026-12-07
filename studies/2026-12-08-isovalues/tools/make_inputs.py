"""Gaussian 09 inputs of the new calculations (iso-value study, 07/12/2026): PBE0/6-31G(d) pop=full
gfprint, as tests/data. Per molecule: OPT (opt freq), TD (10 singlets, geom=check guess=read),
SPplus / SPminus (cation and anion doublets at the OPT geometry, Fukui functions)."""
import glob, os
S = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROUTE = "#p PBE1PBE/6-31G(d) pop=full gfprint"
LINK0 = "%NProcShared=8\n%mem=12GB\n"
for xyz in sorted(glob.glob(os.path.join(S, "new_calculations", "geometries", "*.xyz"))):
    name = os.path.basename(xyz)[:-4]
    lines = open(xyz).read().split("\n")
    atoms = "\n".join(l for l in lines[2:] if l.strip())
    d = os.path.join(S, "new_calculations", name); os.makedirs(d, exist_ok=True)
    jobs = {
        "OPT": f"%Chk=OPT\n{LINK0}{ROUTE} opt freq\n\nOPT {name} (start: {lines[1].strip()})\n\n0 1\n{atoms}\n\n",
        "TD": f"%Chk=TD\n{LINK0}{ROUTE} td=(nstates=10) geom=check guess=read\n\nTD {name}\n\n0 1\n\n",
        "SPplus": f"%Chk=SPplus\n{LINK0}{ROUTE} geom=check\n\nSPplus {name}\n\n1 2\n\n",
        "SPminus": f"%Chk=SPminus\n{LINK0}{ROUTE} geom=check\n\nSPminus {name}\n\n-1 2\n\n",
    }
    for job, text in jobs.items():
        open(os.path.join(d, job + ".inp"), "w").write(text)
    open(os.path.join(d, "jobs.txt"), "w").write("# job [checkpoint to start from]\nOPT\nTD OPT\nSPplus OPT\nSPminus OPT\n")
    print(name, len(atoms.split("\n")), "atoms")
