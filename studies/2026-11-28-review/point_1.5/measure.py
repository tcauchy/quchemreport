"""Point 1.5: Fukui f- with the rotated cation single point, with the code of HEAD (before the fix)."""
import contextlib, io, sys, os
import numpy as np
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from tests.helpers import read_steps
from quchemreport.data_enrichment import calc_orb
from quchemreport.quality_check_engine.conformity import same_geometry
ref = [m for m in read_steps("orca6/h2co/OPT_FREQ.out", "orca")][0]
good = read_steps("orca6/h2co/SPplus.out", "orca")[-1]
rot = read_steps("orca6/h2co_rotated/SPplus_rot90x.out", "orca")[-1]
print("charges:", ref.molecule.charge, good.molecule.charge, rot.molecule.charge)
print("same_geometry(ref, SP) =", same_geometry(ref, good), "; same_geometry(ref, rotated SP) =", same_geometry(ref, rot))
nre = lambda m: m.results.geometry.nuclear_repulsion_energy_from_xyz
print("nuclear repulsion ref / SP / rotated:", nre(ref), nre(good), nre(rot))
step = 0.2
with contextlib.redirect_stdout(io.StringIO()):
    fg, X, Y, Z, rho = calc_orb.Fukui(ref, good, grid_step=step, nproc=8)
    fr, *_ = calc_orb.Fukui(ref, rot, grid_step=step, nproc=8, precomputed_rho_opt=rho)
dv = step ** 3
print(f"integral of f-: correct {fg.sum()*dv:.4f}, rotated {fr.sum()*dv:.4f} (one electron expected)")
print(f"integral of |f-|: correct {np.abs(fg).sum()*dv:.3f}, rotated {np.abs(fr).sum()*dv:.3f}")
print(f"integral of |f-(rotated) - f-(correct)|: {np.abs(fr - fg).sum()*dv:.3f} electron")
print(f"correlation of the two grids: {np.corrcoef(fg.ravel(), fr.ravel())[0, 1]:.3f}")
print(f"min / max of f-: correct {fg.min():.3f} / {fg.max():.3f}; rotated {fr.min():.3f} / {fr.max():.3f} e/bohr^3")
