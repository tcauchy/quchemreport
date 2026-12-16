"""Point "solvent" (04/12/2026): size of the error when the reference and the ions of the CDFT
indices / Fukui functions are not in the same medium.

h2co, at the gas-phase optimized geometry: reference (neutral), cation and anion, in the gas phase
(OPT / OPT_FREQ, SPplus, SPminus) and in water (G09 SMD, ORCA CPCM). In tests/data, SPplus is the
CATION (charge +1, N-1 electrons: "SP minus" of compute.py) and SPminus the ANION (N+1: "SP plus").

Prints, per program: medium, charge, NRE, same_geometry (coordinates AND orientation) against the
gas reference; then I, A, chi, eta, omega, DeltaN and the condensed f+/f- (Mulliken) for
gas / solvent / mixed (gas reference + solvated ions, what quchemreport does today when the ions
are only in water) / mixed reverse; then the Fukui grids f+ and f-: integral, max |f|, and
max |f_mixed - f_x| and integral |f_mixed - f_x| d3r for x = gas, solvent.

usage: python measure_solvent.py   (from the quchemreport checkout, PYTHONPATH set)
"""
import sys

import numpy as np

from quchemreport.data_enrichment import calc_orb
from quchemreport.utility_services.geometry import same_geometry
from quchemreport.utility_services.parameters import GRID_STEP
from tests.helpers import read_steps

CASES = {
    "gaussian": dict(dir="gaussian/h2co", ext="log", ref="OPT", solv="SMD"),
    "orca": dict(dir="orca6/h2co", ext="out", ref="OPT_FREQ", solv="CPCM"),
}


def model(case, name):
    """Last step (LogData) of a log of tests/data."""
    return read_steps(f"{case['dir']}/{name}.{case['ext']}", solver=prog)[-1]


def cdft(ref, anion, cation):
    """A, I, chi, eta, omega, DeltaN (eV), condensed f+ and f- (Mulliken), as quchemreport does."""
    r = calc_orb.CDFT_Indices(ref, anion, cation)
    return r[:6], r[6], r[7]


for prog, case in CASES.items():
    s = case["solv"]
    m = {
        "ref_gas": model(case, case["ref"]), "cat_gas": model(case, "SPplus"), "an_gas": model(case, "SPminus"),
        "ref_solv": model(case, f"SP_{s}"), "cat_solv": model(case, f"SPplus_{s}"), "an_solv": model(case, f"SPminus_{s}"),
    }
    print(f"\n==================== {prog} ({s}) ====================")
    for k, v in m.items():
        g = v.comp_details.general
        print(f"{k:9s} {v.metadata.log_file.split('/')[-1]:28s} charge {v.molecule.charge:+d} "
              f"E {v.results.wavefunction.total_molecular_energy:.8f} Eh  NRE "
              f"{v.results.geometry.nuclear_repulsion_energy_from_xyz:.6f}  same_geometry(ref_gas) "
              f"{same_geometry(m['ref_gas'], v)}  solvent: {g.solvent}")
    sets = {
        "gas": ("ref_gas", "an_gas", "cat_gas"),
        "solvent": ("ref_solv", "an_solv", "cat_solv"),
        "mixed (gas ref, solvated ions)": ("ref_gas", "an_solv", "cat_solv"),
        "mixed (solvated ref, gas ions)": ("ref_solv", "an_gas", "cat_gas"),
    }
    print(f"\n{'set':32s} {'A':>9s} {'I':>9s} {'chi':>9s} {'eta':>9s} {'omega':>9s} {'DeltaN':>9s}   (eV)")
    for label, (r, a, c) in sets.items():
        (A, I, chi, eta, om, dn), fp, fm = cdft(m[r], m[a], m[c])
        print(f"{label:32s} " + " ".join(f"{x:9.4f}" for x in (A, I, chi, eta, om, dn)))
        print(f"{'':32s} f+ Mulliken {np.round(fp, 4).tolist()}  f- Mulliken {np.round(fm, 4).tolist()}")

    print(f"\nFukui grids (step {GRID_STEP} bohr, grid of the reference; e/bohr^3, integrals in e)")
    grids = {}
    for label, (r, a, c) in sets.items():
        fplus, X, Y, Z, rho = calc_orb.Fukui(m[r], m[a], grid_step=GRID_STEP, nproc=4)
        fminus, *_ = calc_orb.Fukui(m[r], m[c], grid_step=GRID_STEP, nproc=4, precomputed_rho_opt=rho)
        d3r = (X[1, 0, 0] - X[0, 0, 0]) * (Y[0, 1, 0] - Y[0, 0, 0]) * (Z[0, 0, 1] - Z[0, 0, 0])
        grids[label] = (fplus, fminus, d3r, X.shape)
        print(f"{label:32s} shape {X.shape}  f+: int {fplus.sum() * d3r:.4f} max|f| {abs(fplus).max():.4f}"
              f"  f-: int {fminus.sum() * d3r:.4f} max|f| {abs(fminus).max():.4f}")
    shapes = {v[3] for v in grids.values()}
    if len(shapes) != 1:
        print("grids differ in shape, no voxel comparison:", shapes)
        continue
    for mixed in ("mixed (gas ref, solvated ions)", "mixed (solvated ref, gas ions)"):
        for x in ("gas", "solvent"):
            out = []
            for i, name in ((0, "f+"), (1, "f-")):
                d = grids[mixed][i] - grids[x][i]
                d3r = grids[x][2]
                out.append(f"{name}: max|diff| {abs(d).max():.4f} int|diff| {abs(d).sum() * d3r:.4f} e")
            print(f"{mixed} vs {x}: " + "  ".join(out))
    for i, name in ((0, "f+"), (1, "f-")):
        d = grids["solvent"][i] - grids["gas"][i]
        print(f"solvent vs gas (both consistent) {name}: max|diff| {abs(d).max():.4f} "
              f"int|diff| {abs(d).sum() * grids['gas'][2]:.4f} e")
sys.stdout.flush()
