"""Point "solvent", commit 3 evidence: which cation ion_single_point takes when the YAML lists the gas-phase
reference, the cation in water, then the cation in the gas phase (check off), and the resulting I (eV)."""
import contextlib, io, tempfile, yaml
from quchemreport.config.config import Config
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.data_enrichment.compute import ion_single_point
from quchemreport.data_enrichment import calc_orb
from tests.helpers import report_config
for solver, folder, ext, ref, suf, rtype in (("gaussian", "gaussian/h2co", "log", "OPT", "SMD", ["opt"]),
                                             ("orca", "orca6/h2co", "out", "OPT_FREQ", "CPCM", ["opt", "freq"])):
    for order in ([f"SPplus_{suf}", "SPplus"], ["SPplus", f"SPplus_{suf}"]):
        cfg = report_config([{"path": f"{folder}/{ref}.{ext}", "type": rtype, "reference": True}]
                            + [{"path": f"{folder}/{n}.{ext}", "type": ["sp"]} for n in order], solver)
        cfg["quality_control"]["checks"]["solvent"] = False
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            _, models = process_logfile_list(Config(**yaml.safe_load(yaml.safe_dump(cfg))), log_storage_path=tmp)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cation = ion_single_point(models, [m.molecule.charge for m in models], 1, models[0])
        I = calc_orb.CDFT_Indices(models[0], None, cation)[1]
        print(f"{solver} YAML order {order}: chosen {cation.metadata.log_file.split('/')[-1]} "
              f"({cation.comp_details.general.solvent}), I = {I:.4f} eV; printed: {out.getvalue().strip()}")
