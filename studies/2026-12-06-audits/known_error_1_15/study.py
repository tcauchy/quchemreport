"""Known error 1.15 (MEP extrema of a linear molecule), study of 15/12/2026, approved by Thomas Cauchy.

For the O2 logs of the snapshots o2_g09 and o2_orca, the molecule is translated by a random vector of a given
length (bohr; a translation changes no physical value, only where the molecule falls on the grid, whose bounds
are rounded to the bohr) and the MEP extrema are computed as the report does (MEP_on_grid at GRID_STEP,
mep_surface_extrema, merge_rings). Printed per run: the extrema after the prominence filter and merge_rings, and
the waist maxima before the filter (PROMINENCE_MIN set to 0) with their prominences.
usage (from a checkout): python study.py OUT.tsv [n_seeds]
"""
import contextlib, copy, io, sys, tempfile
sys.path.insert(0, ".")
import numpy as np
import yaml
from quchemreport.config.config import Config
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.data_enrichment import electrostatic_potential, mep_surface
from quchemreport.data_enrichment.wavefunction import _view_and_centre
from quchemreport.utility_services import units
from quchemreport.utility_services.parameters import GRID_STEP
from tests.helpers import report_config

CASES = {"o2_g09": ("gaussian", "gaussian/o2/OPT.log", ["opt"]),
         "o2_orca": ("orca", "orca6/o2/OPT_FREQ.out", ["opt", "freq"])}
LENGTHS = [0.0, 1e-10, 1e-8, 1e-6, 1e-3, 3e-2]
KCAL = units.KCAL_MOL_PER_HARTREE


def reference(solver, path, types):
    cfg = report_config([{"path": path, "type": types, "reference": True}], solver)
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        return process_logfile_list(Config(**yaml.safe_load(yaml.safe_dump(cfg))), log_storage_path=tmp)[1][0]


def waist(e, coords):
    """(axial position from the centre, radius), bohr."""
    c = coords.mean(0); axis = coords[1] - coords[0]; axis /= np.linalg.norm(axis)
    p = np.asarray(e["position"]) - c; t = p @ axis
    return t, np.linalg.norm(p - t * axis)


def describe(e, coords):
    t, r = waist(e, coords)
    return (f'{e["kind"]} {e["value"] * KCAL:+.3f} atom{e["atom"] + 1} t={t:+.3f} r={r:.3f}'
            + (" ring" if e.get("ring") else "") + (f' prom={e["prominence"] * KCAL:.3f}' if "prominence" in e else ""))


out = open(sys.argv[1], "w")
n_seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 10
out.write("case\tlength\tseed\tring_max_found\tfinal_extrema\twaist_maxima_before_filter\n")
for case, (solver, path, types) in CASES.items():
    ref0 = reference(solver, path, types)
    up = _view_and_centre(ref0)[2]
    for length in LENGTHS:
        for seed in range(1 if length == 0.0 else n_seeds):
            ref = copy.deepcopy(ref0)
            v = np.random.default_rng(seed).normal(size=3); v *= length / np.linalg.norm(v)
            xyz = np.asarray(ref.results.geometry.elements_3D_coords, dtype=float).reshape(-1, 3) + v * units.ANGSTROM_PER_BOHR
            ref.results.geometry.elements_3D_coords = xyz.ravel().tolist() if np.ndim(ref0.results.geometry.elements_3D_coords) == 1 else xyz.tolist()
            coords = xyz / units.ANGSTROM_PER_BOHR
            rho, MEP, X, Y, Z, _ = electrostatic_potential.MEP_on_grid(ref, grid_step=GRID_STEP, nproc=4)
            Zs = list(ref.molecule.atoms_Z)
            final = mep_surface.merge_rings(mep_surface.mep_surface_extrema(rho, MEP, X, Y, Z, coords, atoms_Z=Zs), coords, up)
            saved = mep_surface.PROMINENCE_MIN
            mep_surface.PROMINENCE_MIN = 0.0
            try:
                every = mep_surface.mep_surface_extrema(rho, MEP, X, Y, Z, coords, atoms_Z=Zs)
            finally:
                mep_surface.PROMINENCE_MIN = saved
            waist_max = [e for e in every if e["kind"] == "max" and abs(waist(e, coords)[0]) < 0.3 and waist(e, coords)[1] > 0.3]
            found = any(e["kind"] == "max" and e.get("ring") and abs(waist(e, coords)[0]) < 0.3 for e in final)
            out.write(f"{case}\t{length:g}\t{seed}\t{found}\t{' | '.join(describe(e, coords) for e in final)}\t"
                      f"{' | '.join(describe(e, coords) for e in waist_max)}\n")
            out.flush()
            print(case, length, seed, found, flush=True)
