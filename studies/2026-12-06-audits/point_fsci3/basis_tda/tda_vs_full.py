"""F-SCI-3 (14/12/2026): in TDA, which gauge is closer to full TD-DFT? HCFClBr, ORCA 6.1 PBE0, 20 roots.
Relative RMS distance of the TDA CD curves (length, velocity) to the full TD-DFT curve (velocity; length and velocity
coincide in full TD-DFT at large basis) of the same basis and of def2-QZVPPD.
usage: python tda_vs_full.py  (from basis_tda/, full TD-DFT outputs in ../basis/)"""
import numpy as np
import cclib
from quchemreport.data_enrichment import spectra
from quchemreport.data_enrichment.chiroptics import rotatory_strengths_velocity
from quchemreport.utility_services.parameters import SPECTRUM_FWHM
bases = ["def2-SVP", "def2-TZVP", "def2-TZVPD", "def2-QZVPPD"]
def read(path):
    d = cclib.io.ccread(path)
    return (np.asarray(d.etenergies, float), np.asarray(d.etrotats, float),
            np.asarray(rotatory_strengths_velocity(d.etenergies, d.etveldips, d.etmagdips), float))
tda = {b: read(f"hcfclbr_{b}.out") for b in bases}
full = {b: read(f"../basis/hcfclbr_{b}.out") for b in bases}
allsets = list(tda.values()) + list(full.values())
x = np.linspace(min(e.min() for e, _, _ in allsets) - 2 * SPECTRUM_FWHM, min(e.max() for e, _, _ in allsets) - SPECTRUM_FWHM, 2000)
s = SPECTRUM_FWHM / (2 * np.sqrt(np.log(2)))
def curve(e, r):
    return sum(h * np.exp(-((x - ei) / s) ** 2) for ei, h in zip(e, spectra.CD_heights(list(e), list(r), SPECTRUM_FWHM)))
rms = lambda y: np.sqrt(np.mean(y * y))
ref = curve(full["def2-QZVPPD"][0], full["def2-QZVPPD"][2])
print(f"window {1e7 / x[0]:.0f}-{1e7 / x[-1]:.0f} nm")
print("basis\tTDA-len vs full(same)\tTDA-vel vs full(same)\tTDA-len vs full(QZVPPD)\tTDA-vel vs full(QZVPPD)\tfull(same) vs full(QZVPPD)")
for b in bases:
    fs = curve(full[b][0], full[b][2])
    tl, tv = curve(tda[b][0], tda[b][1]), curve(tda[b][0], tda[b][2])
    print(f"{b}\t{rms(tl - fs) / rms(fs):.2f}\t{rms(tv - fs) / rms(fs):.2f}\t{rms(tl - ref) / rms(ref):.2f}\t{rms(tv - ref) / rms(ref):.2f}\t{rms(fs - ref) / rms(ref):.2f}")
