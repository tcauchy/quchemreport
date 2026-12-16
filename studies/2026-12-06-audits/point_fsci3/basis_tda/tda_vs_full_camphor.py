"""F-SCI-3 (15/12/2026): in TDA, which gauge is closer to full TD-DFT? Camphor, ORCA 6.1 PBE0, same inputs as
../basis/ except tda true (job 63278). Same measure as tda_vs_full.py (HCFClBr); the reference basis is def2-TZVPD,
the largest of the camphor full TD-DFT series (no def2-QZVPPD for camphor). Also prints the sticks of the first
states, to see sign agreements.
usage: python tda_vs_full_camphor.py  (from basis_tda/, TDA outputs in cam/, full TD-DFT outputs in ../basis/)"""
import numpy as np
import cclib
from quchemreport.data_enrichment import spectra
from quchemreport.data_enrichment.chiroptics import rotatory_strengths_velocity
from quchemreport.utility_services.parameters import SPECTRUM_FWHM
bases = ["def2-SVP", "def2-TZVP", "def2-TZVPD"]
REF = "def2-TZVPD"
def read(path):
    d = cclib.io.ccread(path)
    return (np.asarray(d.etenergies, float), np.asarray(d.etrotats, float),
            np.asarray(rotatory_strengths_velocity(d.etenergies, d.etveldips, d.etmagdips), float))
tda = {b: read(f"cam/camphor_{b}.out") for b in bases}
full = {b: read(f"../basis/camphor_{b}.out") for b in bases}
allsets = list(tda.values()) + list(full.values())
x = np.linspace(min(e.min() for e, _, _ in allsets) - 2 * SPECTRUM_FWHM, min(e.max() for e, _, _ in allsets) - SPECTRUM_FWHM, 2000)
s = SPECTRUM_FWHM / (2 * np.sqrt(np.log(2)))
def curve(e, r):
    return sum(h * np.exp(-((x - ei) / s) ** 2) for ei, h in zip(e, spectra.CD_heights(list(e), list(r), SPECTRUM_FWHM)))
rms = lambda y: np.sqrt(np.mean(y * y))
ref = curve(full[REF][0], full[REF][2])
print(f"window {1e7 / x[0]:.0f}-{1e7 / x[-1]:.0f} nm")
print(f"basis\tTDA-len vs full(same)\tTDA-vel vs full(same)\tTDA-len vs full({REF})\tTDA-vel vs full({REF})\tTDA-len vs TDA-vel\tfull(same) vs full({REF})")
for b in bases:
    fs = curve(full[b][0], full[b][2])
    tl, tv = curve(tda[b][0], tda[b][1]), curve(tda[b][0], tda[b][2])
    print(f"{b}\t{rms(tl - fs) / rms(fs):.2f}\t{rms(tv - fs) / rms(fs):.2f}\t{rms(tl - ref) / rms(ref):.2f}\t"
          f"{rms(tv - ref) / rms(ref):.2f}\t{2 * rms(tl - tv) / (rms(tl) + rms(tv)):.2f}\t{rms(fs - ref) / rms(ref):.2f}")
print("\nfirst 6 states, R in 1e-40 cgs: TDA len / TDA vel | full len / full vel")
for b in bases:
    print(b)
    for i in range(6):
        print(f"  S{i + 1}  {tda[b][1][i]:+8.2f} / {tda[b][2][i]:+8.2f}  |  {full[b][1][i]:+8.2f} / {full[b][2][i]:+8.2f}")
