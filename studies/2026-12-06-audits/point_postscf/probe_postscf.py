"""F-SCI-2 / F-ENG-1 probe (14/12/2026, read only): what cclib reads for post-SCF logs (methods, functional,
dispersion, basis set, keywords, energies) and what scanlog.logfile_to_obj makes of it (functional, last_theory,
list_theory, total energy), next to two DFT logs. Run from the repository root:
python -I validation/audits_20261206/point_postscf/probe_postscf.py OUT_DIR LOG.gz ...
"""
import gzip, io, os, shutil, sys, traceback
sys.path.insert(0, os.getcwd())
import cclib
from quchemreport.parser_engine import scanlog

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
for gz in sys.argv[2:]:
    name = gz.replace("tests/data/", "")
    log = os.path.join(out, name.replace("/", "__")[:-3])
    with gzip.open(gz, "rb") as s, open(log, "wb") as d:
        shutil.copyfileobj(s, d)
    print(f"===== {name}")
    data = cclib.io.ccread(log)
    md = data.metadata
    for k in ("package", "package_version", "methods", "functional", "dispersion", "basis_set", "keywords",
              "excited_states_method", "unrestricted"):
        v = md.get(k)
        print(f"  cclib {k:22s} {str(v)[:200]}")
    for a in ("scfenergies", "mpenergies", "ccenergies", "dispersionenergies"):
        v = getattr(data, a, None)
        print(f"  cclib {a:22s} {None if v is None else [list(x) if hasattr(x, '__len__') else x for x in v][-1:]}")
    try:
        dm = scanlog.logfile_to_obj(log)
        g = dm.comp_details.general
        print(f"  scanlog functional={g.functional!r} dispersion={g.dispersion!r} last_theory={g.last_theory!r} "
              f"list_theory={g.list_theory!r} all_unique={g.all_unique_theory!r}")
        w = dm.results.wavefunction
        print(f"  scanlog total_molecular_energy={w.total_molecular_energy!r}")
    except Exception as e:
        print("  scanlog FAILED:", type(e).__name__, str(e).splitlines()[0][:200])
        print("   ", "".join(traceback.format_exception(e)[-3:-1]).replace("\n", " | ")[:400])
