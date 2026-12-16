"""MEP extrema on the 0.001 e-/bohr3 surface: topological prominence (persistence) and grouping of
equivalent extrema (point 17 of the report review), on the calibration set of 24/11/2026
(../../calculs_20261123/mep_extrema_stats/selection.tsv, 150 Gaussian logs of the laboratory).

For each log, saves the surface mesh and the MEP on it (mesh/<n>.npz, to redo any analysis
without recomputing) and writes one JSON line: every extremum found by the current method
(mep_surface.local_extrema, radius 1 bohr) with its shell prominence (current criterion) and its
topological prominence, the nearest atom and its symmetry class in the molecular graph (Open
Babel), plus the persistence of every vertex extremum of the mesh (without the radius).

Usage: mep_topology.py PART NPARTS [LOG ...] -> results_PART.jsonl (restartable)."""
import contextlib, io, json, os, sys, tempfile, time, traceback
import numpy as np

sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from quchemreport.parser_engine.scanlog import logfile_to_obj, split_logfile, last_geometry_xyz
from quchemreport.data_enrichment import calc_orb, mep_surface
from scipy.interpolate import RegularGridInterpolator
from scipy.sparse import coo_matrix

ROOT = "..."       # folder of the 146 logs, not published
HERE = os.path.dirname(os.path.abspath(__file__))
SELECTION = os.path.join(HERE, "..", "..", "calculs_20261123", "mep_extrema_stats", "selection.tsv")
NPROC = int(os.environ.get("SLURM_CPUS_PER_TASK", 8))
MAX_POINTS = 30e6
KCAL = 627.5094740631
BOHR = 0.52917721092
PERSISTENCE_KEEP = 0.05     # kcal/mol: vertex extrema less persistent than this are not written


def neighbours(n, triangles):
    """CSR adjacency (indptr, indices) of the mesh vertices."""
    i = np.concatenate([triangles[:, 0], triangles[:, 1], triangles[:, 2], triangles[:, 1], triangles[:, 2], triangles[:, 0]])
    j = np.concatenate([triangles[:, 1], triangles[:, 2], triangles[:, 0], triangles[:, 0], triangles[:, 1], triangles[:, 2]])
    m = coo_matrix((np.ones(len(i), dtype=np.int8), (i, j)), shape=(n, n)).tocsr()
    m.sum_duplicates()
    return m.indptr, m.indices


def persistence(values, indptr, indices, sign):
    """Topological prominence of every vertex extremum of values on the mesh (0-dimensional
    persistence): sign = +1 for maxima, -1 for minima. Vertices are added from the most extreme
    (union-find); when two components meet at a vertex (a saddle), the one born at the less
    extreme value dies there, with prominence |V_birth - V_saddle|. The most extreme vertex of
    each connected surface never dies: its prominence is |V_birth - V_last| (whole range).
    Returns {vertex: prominence} (same unit as values)."""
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

    prominence = {}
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
            if dying != v:
                prominence[dying] = float(sign * (values[dying] - values[v]))
            parent[younger] = older
    last = values[order[-1]]
    for root in {find(v) for v in range(len(values))}:
        prominence[birth[root]] = float(sign * (values[birth[root]] - last))
    return prominence


def symmetry_classes(model):
    """Symmetry class of each atom in the molecular graph (Open Babel OBGraphSym)."""
    from openbabel import openbabel as ob, pybel
    mol = pybel.readstring("xyz", last_geometry_xyz(model._cclib)).OBMol
    classes = ob.vectorUnsignedInt()
    ob.OBGraphSym(mol).GetSymmetry(classes)
    return [int(c) for c in classes]


def analyse(path, mesh_file):
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        steps = split_logfile(path, "gaussian", tmp)
        models = []
        for s in steps:
            m = logfile_to_obj(s)
            import cclib
            m._cclib = cclib.io.ccread(s)
            models.append(m)
    models = [m for m in models if m.results.wavefunction.MO_coefs]
    model = models[-1]
    geo = np.asarray(model.results.geometry.elements_3D_coords).reshape(-1, 3) / BOHR
    Zs = list(model.molecule.atoms_Z)
    box = np.prod(np.ptp(geo, axis=0) + 10.0)
    step = max(0.1, round((box / MAX_POINTS) ** (1 / 3), 3))
    with contextlib.redirect_stdout(io.StringIO()):
        rho, V, X, Y, Z, _ = calc_orb.Potential(model, grid_step=step, nproc=NPROC)
    points, triangles = mep_surface.isosurface(rho, X, Y, Z, mep_surface.MEP_SURFACE_ISOVALUE)
    values = RegularGridInterpolator((X[:, 0, 0], Y[0, :, 0], Z[0, 0, :]), V, bounds_error=False,
                                     fill_value=None)(points)
    np.savez_compressed(mesh_file, points=points.astype(np.float32), triangles=triangles.astype(np.int32),
                        values=values.astype(np.float32), geo=geo, Zs=np.array(Zs), step=step)
    indptr, indices = neighbours(len(points), triangles)
    topo = {"min": persistence(values, indptr, indices, -1.0), "max": persistence(values, indptr, indices, 1.0)}
    classes = symmetry_classes(model)
    found = mep_surface.local_extrema(points, triangles, values)
    shell = mep_surface.prominences(points, values, found)
    extrema = []
    for (kind, i), prom in zip(found, shell):
        d = np.linalg.norm(points[i] - geo, axis=1)
        atom = int(np.argmin(d))
        extrema.append({"kind": kind, "vertex": int(i), "value": float(values[i] * KCAL),
                        "shell_prominence": None if prom is None else prom * KCAL,
                        "topo_prominence": topo[kind].get(int(i), 0.0) * KCAL,
                        "atom": atom, "atom_Z": int(Zs[atom]), "atom_class": classes[atom],
                        "distance": float(d[atom] * BOHR), "position": (points[i] * BOHR).round(4).tolist()})
    vertex_extrema = {kind: sorted(((int(v), p * KCAL) for v, p in topo[kind].items() if p * KCAL >= PERSISTENCE_KEEP),
                                   key=lambda x: -x[1]) for kind in topo}
    return {"charge": int(model.molecule.charge or 0), "natoms": len(Zs), "step": step,
            "n_vertices": int(len(points)), "atom_classes": classes, "Zs": Zs, "extrema": extrema,
            "persistent_vertices": vertex_extrema}


if __name__ == "__main__":
    PART, NPARTS = int(sys.argv[1]), int(sys.argv[2])
    out = os.path.join(HERE, f"results_{PART}.jsonl")
    os.makedirs(os.path.join(HERE, "mesh"), exist_ok=True)
    done = {json.loads(l)["log"] for l in open(out) if l.strip()} if os.path.isfile(out) else set()
    if len(sys.argv) > 3:
        logs = [(p, "", "") for p in sys.argv[3:]]
    else:
        logs = [l.rstrip("\n").split("\t") for l in open(SELECTION) if l.strip()]
    for k, (log, _, _) in enumerate(logs):
        if k % NPARTS != PART or log in done:
            continue
        record = {"log": log}
        t0 = time.time()
        try:
            path = log if os.path.isabs(log) else os.path.join(ROOT, log)
            record.update(analyse(path, os.path.join(HERE, "mesh", f"{k:03d}.npz")))
            record["mesh"] = f"mesh/{k:03d}.npz"
        except Exception as e:
            record["error"] = f"{type(e).__name__}: {e}"
            record["trace"] = traceback.format_exc()[-800:]
        record["seconds"] = round(time.time() - t0, 1)
        with open(out, "a") as fd:
            fd.write(json.dumps(record) + "\n")
        print(log, record.get("error", f"{len(record.get('extrema', []))} extrema"), f"{record['seconds']} s", flush=True)
