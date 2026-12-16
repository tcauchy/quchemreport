"""F-SCI-3, question of Thomas Cauchy (14/12/2026): "En valeur, qui est le plus vrai entre les deux ?"
Basis-set convergence of the CD curves of each gauge, ORCA 6.1 PBE0 full TD-DFT, 20 roots.
Reference: the largest basis. Common window: up to the lowest of the last root energies of all bases.
For each basis and gauge: relative RMS distance to each reference curve (RMS(curve - ref) / RMS(ref)), and the
agreement of the two gauges in the same basis. Also the first 3 states (valence, unambiguous) per basis.
usage: python converge.py MOLECULE BASIS... (last = reference)
"""
import sys
import numpy as np
import cclib
from quchemreport.data_enrichment import spectra
from quchemreport.data_enrichment.chiroptics import rotatory_strengths_velocity
from quchemreport.utility_services.parameters import SPECTRUM_FWHM

mol, bases = sys.argv[1], sys.argv[2:]
data = {}
for b in bases:
    d = cclib.io.ccread(f"{mol}_{b}.out")
    data[b] = (np.asarray(d.etenergies, float), np.asarray(d.etrotats, float),
               np.asarray(rotatory_strengths_velocity(d.etenergies, d.etveldips, d.etmagdips), float))
top = min(e.max() for e, _, _ in data.values()) - SPECTRUM_FWHM
x = np.linspace(min(e.min() for e, _, _ in data.values()) - 2 * SPECTRUM_FWHM, top, 2000)

def curve(e, r):
    h = spectra.CD_heights(list(e), list(r), SPECTRUM_FWHM)
    return sum(hi * np.exp(-((x - ei) / (SPECTRUM_FWHM / (2 * np.sqrt(np.log(2))))) ** 2) for ei, hi in zip(e, h))

curves = {b: (curve(e, rl), curve(e, rv)) for b, (e, rl, rv) in data.items()}
ref_l, ref_v = curves[bases[-1]]
rms = lambda y: np.sqrt(np.mean(y * y))
print(f"{mol}: window {1e7 / x[0]:.0f}-{1e7 / x[-1]:.0f} nm; reference {bases[-1]}; "
      f"length vs velocity at the reference: {rms(ref_l - ref_v) / rms(ref_v):.2f}")
print("basis\tlen vs ref_len\tvel vs ref_vel\tlen vs ref_vel\tvel vs ref_len\tlen vs vel (same basis)")
for b in bases:
    l, v = curves[b]
    print(f"{b}\t{rms(l - ref_l) / rms(ref_l):.2f}\t{rms(v - ref_v) / rms(ref_v):.2f}\t{rms(l - ref_v) / rms(ref_v):.2f}"
          f"\t{rms(v - ref_l) / rms(ref_l):.2f}\t{rms(l - v) / rms(v):.2f}")
print("first states: basis  E(nm)  R(length)/R(velocity)")
for b in bases:
    e, rl, rv = data[b]
    print(f"  {b:12s} " + "  ".join(f"S{k + 1} {1e7 / e[k]:.0f} {rl[k]:+.2f}/{rv[k]:+.2f}" for k in range(3)))
