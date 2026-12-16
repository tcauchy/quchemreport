"""F-SCI-3 calibration of the "gauges disagree" rule (14/12/2026; 10 % proposed, Thomas Cauchy: "a calibrer").

For each log with both gauges: the CD curves from R(velocity) and R(length), with the functions and default width
of the report (data_enrichment.spectra, parameters.SPECTRUM_FWHM). A band = a local extremum of |curve| of either
gauge. For each band: its height relative to the largest |value| of its curve, and whether the other curve has
the opposite sign there. Printed per log: the largest relative height of a band whose sign the other gauge
contradicts (0 when none), and those bands (nm, height %, curve). A threshold t flags the log when that number
is >= t.
usage: python calibrate.py LOG...
"""
import gzip, os, shutil, sys, tempfile
import numpy as np
import cclib
from quchemreport.data_enrichment import spectra
from quchemreport.data_enrichment.chiroptics import rotatory_strengths_velocity
from quchemreport.utility_services.parameters import SPECTRUM_FWHM

def curve(energies, rot):
    start, end, n = spectra.spectrum_grid(list(energies), SPECTRUM_FWHM, None)
    x, y = spectra.gaussian_spectrum(start, end, n, list(energies), [spectra.CD_heights(list(energies), list(rot), SPECTRUM_FWHM)], SPECTRUM_FWHM)
    return np.asarray(x, float), np.asarray(y, float).ravel()

def contradicted(x, main, other, name):
    peak = np.max(np.abs(main)) or 1.0
    out = []
    for i in range(1, len(main) - 1):
        if abs(main[i]) >= abs(main[i - 1]) and abs(main[i]) >= abs(main[i + 1]) and abs(main[i]) > 0:
            if main[i] * other[i] < 0:
                out.append((abs(main[i]) / peak, 1e7 / x[i], name))
    return out

print("log\tworst_contradicted_band_%\tbands (nm height% curve)")
for path in sys.argv[1:]:
    tmp = None
    if path.endswith(".gz"):
        tmp = tempfile.NamedTemporaryFile(suffix=os.path.splitext(path[:-3])[1], delete=False)
        shutil.copyfileobj(gzip.open(path), tmp); tmp.close()
    try:
        d = cclib.io.ccread(tmp.name if tmp else path)
    except Exception as e:
        print(f"{path}\tREAD ERROR {type(e).__name__}"); continue
    finally:
        if tmp: os.unlink(tmp.name)
    rl = getattr(d, "etrotats", None)
    if rl is None or getattr(d, "etveldips", None) is None or getattr(d, "etmagdips", None) is None:
        continue
    rv = rotatory_strengths_velocity(d.etenergies, d.etveldips, d.etmagdips)
    if rv is None or not np.any(np.abs(rl) > 0):
        continue
    x, yv = curve(d.etenergies, rv)
    _, yl = curve(d.etenergies, rl)
    bands = sorted(contradicted(x, yv, yl, "vel") + contradicted(x, yl, yv, "len"), reverse=True)
    worst = bands[0][0] if bands else 0.0
    print(f"{path}\t{100 * worst:.1f}\t" + " ".join(f"{nm:.0f}nm:{100 * h:.0f}%{c}" for h, nm, c in bands[:6]))
