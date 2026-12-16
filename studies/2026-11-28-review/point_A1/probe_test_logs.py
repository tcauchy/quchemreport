"""A1: what cclib reads about the medium and the dispersion, versus what the input asked for,
on every log of tests/data (read-only). Usage: python probe_test_logs.py <tests/data dir>."""
import gzip, io, logging, sys, pathlib, re
import cclib

root = pathlib.Path(sys.argv[1])
SOLV = re.compile(r"scrf|cpcm|smd|cosmo|alpb|ddcosmo|pcm", re.I)
DISP = re.compile(r"empiricaldispersion|\bd3|\bd4|\bd2\b|d3bj|\bnl\b|vv10|b97d|wb97xd|wb97x-d|b97-d", re.I)
for path in sorted(p for p in root.rglob("*") if p.suffix in (".log", ".out", ".gz") and p.is_file()):
    try:
        text = gzip.open(path, "rt").read() if path.suffix == ".gz" else path.read_text(errors="replace")
        data = cclib.io.ccread(io.StringIO(text), loglevel=logging.ERROR)
    except Exception as exc:  # probe only: report and continue
        print(f"{path.relative_to(root)}\tERROR {type(exc).__name__}")
        continue
    if data is None:
        continue
    md = data.metadata
    kw = " | ".join(md.get("keywords") or [])
    inp = md.get("input_file_contents") or ""
    asked_solv = bool(SOLV.search(kw) or SOLV.search(inp))
    asked_disp = bool(DISP.search(kw) or DISP.search(inp))
    print(f"{path.relative_to(root)}\tprog={md.get('package')}\tsolv_model={md.get('solvent_model')}"
          f"\tsolv_name={md.get('solvent_name')}\tasked_solv={asked_solv}\tdisp={md.get('dispersion')}"
          f"\tdispE={hasattr(data,'dispersionenergies')}\tasked_disp={asked_disp}\tkw={kw[:110]}")
