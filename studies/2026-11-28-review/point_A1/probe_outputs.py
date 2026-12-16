"""A1: for each probe output, what the program did (normal termination), what cclib reads
(solvent_model, solvent_name, epsilon, dispersion, dispersion energy) and what quchemreport
8bcdb51 shows (scanlog.solvent_description, log_data.functional_label).
Usage: python probe_outputs.py <folder of .log/.out>"""
import io, logging, pathlib, sys
import cclib
from quchemreport.parser_engine.scanlog import solvent_description
from quchemreport.utility_services.log_data import functional_label

for path in sorted(pathlib.Path(sys.argv[1]).glob("*")):
    if path.suffix not in (".log", ".out"):
        continue
    text = path.read_text(errors="replace")
    normal = "Normal termination" in text or "ORCA TERMINATED NORMALLY" in text
    try:
        data = cclib.io.ccread(io.StringIO(text), loglevel=logging.ERROR)
    except Exception as exc:  # probe only
        print(f"{path.stem:15s} normal={normal} cclib ERROR {type(exc).__name__}: {exc}")
        continue
    md = data.metadata
    eps = (md.get("solvent_params") or {}).get("epsilon")
    disp_e = getattr(data, "dispersionenergies", None)
    func = md.get("functional")
    print(f"{path.stem:15s} normal={normal!s:5s} model={md.get('solvent_model')!s:11s} "
          f"name={md.get('solvent_name')!s:8s} eps={eps!s:8s} disp={md.get('dispersion')!s:7s} "
          f"dispE={None if disp_e is None else round(float(disp_e[-1]), 8)!s:12s} "
          f"| shown: medium={solvent_description(md)[0]!r} level={functional_label(func, md.get('dispersion'))!r}")
