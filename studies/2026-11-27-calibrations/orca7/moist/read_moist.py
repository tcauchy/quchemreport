"""What cclib and QuChemReport read from the ORCA 7.0 MOIST test logs (12/12/2026).

For each log: final SCF energy (cclib), the solvent fields of the cclib metadata, the solvation
request and the medium that the report would show (scanlog.solvation_request / solvent_description),
and whether the log has a MOIST block. The energy difference to the gas-phase log tells whether a
solvent was really applied.
"""
import contextlib
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(HERE))))

import cclib  # noqa: E402

from quchemreport.parser_engine.scanlog import solvation_request, solvent_description  # noqa: E402

HARTREE_TO_KCAL = 627.5094740631  # CODATA 2018 via 1 Eh = 2625.4996394799 kJ/mol / 4.184

jobs = ["gas", "cpcm_native", "moist_cpcm_svdw", "moist_iefpcm_solvent", "moist_block"]
e_gas = None
for job in jobs:
    path = os.path.join(HERE, job + ".out")
    if not os.path.exists(path):
        print(f"{job}: no output")
        continue
    text = open(path, errors="replace").read()
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        data = cclib.io.ccread(path)
    if data is None or not hasattr(data, "scfenergies"):
        print(f"{job}: cclib read nothing (terminated normally: {'ORCA TERMINATED NORMALLY' in text})")
        continue
    e = data.scfenergies[-1] / 27.211386245988  # cclib gives eV; back to hartree (CODATA 2018)
    if job == "gas":
        e_gas = e
    md = data.metadata
    diff = f"{(e - e_gas) * HARTREE_TO_KCAL:+.2f} kcal/mol vs gas" if e_gas is not None else ""
    print(f"== {job}: E = {e:.8f} Eh {diff}")
    print(f"   MOIST block in the log: {'MOIST' in text}")
    print(f"   cclib: solvent_model={md.get('solvent_model')!r}, solvent_name={md.get('solvent_name')!r}, "
          f"solvent_params={md.get('solvent_params')!r}")
    print(f"   cclib keywords: {md.get('keywords')}")
    print(f"   QuChemReport: request={solvation_request(md)!r}; medium shown={solvent_description(md)[0]!r}")
