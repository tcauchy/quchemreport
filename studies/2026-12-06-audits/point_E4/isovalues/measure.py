"""E4 / isovalues (07/12/2026, read-only, code 0990514): what the iso-values of CalcCutOff (share of the
integral of psi of each sign, 20 % for the MOs) mean in terms of psi^2, and which iso-values other
conventions give. usage (repository root): python measure.py LOG [LOG...]"""
import sys
import numpy as np
from quchemreport.parser_engine.scanlog import logfile_to_obj
from quchemreport.data_enrichment import calc_orb
from quchemreport.visualization_engine.visu_mayavi import CalcCutOff

STEP = 0.075   # bohr, GRID_STEP of the reports

def psi2_iso(psi, share):
    """|psi| value whose surface encloses share of psi^2 (cumulative density)."""
    v = np.sort(np.abs(psi).ravel())[::-1]
    c = np.cumsum(v**2) / np.sum(v**2)
    return v[np.searchsorted(c, share)]

for path in sys.argv[1:]:
    m = logfile_to_obj(path)
    homo = m.results.wavefunction.homo_indexes[0]
    labels = {homo - 1: "HOMO-1", homo: "HOMO", homo + 1: "LUMO", homo + 2: "LUMO+1"}
    mos, X, Y, Z = calc_orb.MO(m, list(labels), "none", grid_step=STEP, nproc=8)
    d3r = STEP**3
    print(f"== {path}  grid {mos.shape[1:]}, step {STEP} bohr")
    print(f"{'MO':8s} {'norm':>6s} {'CalcCutOff 20% +/-':>20s} {'psi2 inside':>11s} {'iso 80% psi2':>12s} {'iso 90% psi2':>12s} {'psi2 in |psi|>0.02':>18s} {'>0.05':>6s}")
    for psi, label in zip(mos, labels.values()):
        norm = np.sum(psi**2) * d3r
        cp, cn = CalcCutOff(psi, IsoContourPercent=20)
        inside = (np.sum(psi[psi >= cp]**2) + np.sum(psi[psi <= cn]**2)) * d3r / norm
        f02 = np.sum(psi[np.abs(psi) >= 0.02]**2) * d3r / norm
        f05 = np.sum(psi[np.abs(psi) >= 0.05]**2) * d3r / norm
        print(f"{label:8s} {norm:6.3f} {cp:+9.4f} / {cn:+8.4f} {inside:11.2f} {psi2_iso(psi, .8):12.4f} {psi2_iso(psi, .9):12.4f} {f02:18.2f} {f05:6.2f}")
