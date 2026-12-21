"""A reference without orbitals borrows those of a log of the same electronic state: same SCF energy as well.

conformity.select_reference_data (Thomas Cauchy, 21/12/2026, with finding B1 of the Codex review of ce581b5): same
charge, multiplicity, geometry, medium and level of theory do not make the same state. The tolerance,
parameters.SAME_STATE_SCF_TOLERANCE, is measured on the pairs of tests/data (its comment).
"""
import contextlib
import io
import re
import tempfile

from quchemreport.config.config import Config
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.quality_check_engine import conformity
from quchemreport.utility_services.parameters import SAME_STATE_SCF_TOLERANCE
from tests.datafiles import log
from tests.helpers import report_config


def validated(entries, solver="gaussian"):
    """Models, validated data and console output of the conformity checks of these YAML entries."""
    config = Config(**report_config(entries, solver))
    out = io.StringIO()
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        models = process_logfile_list(config, tmp)[1]
        result = conformity.tests(models, config)
    return models, result, out.getvalue()


def scf_done(relpath):
    """The "SCF Done" energies of a Gaussian log, in hartree, read from its text (independent of cclib)."""
    with open(log(relpath)) as fd:
        return [float(x) for x in re.findall(r"SCF Done:\s+E\(\S+\)\s+=\s+(-?\d+\.\d+)", fd.read())]


def test_external_iteration_does_not_lend_its_orbitals():
    """Real Link1 file (Slurm job 65973, tests/data/README.md): h2co in water, the optimization without orbitals, then a
    TD external iteration on S1 and a neutral single point, both with orbitals, at the optimized geometry. The last SCF of
    the external iteration is the ground state in the reaction field of S1, 1.75e-3 hartree above the optimization: its
    orbitals are not those of the reference, which takes those of the single point (the same energy). Until 21/12/2026
    the first log with orbitals and the same charge, multiplicity, geometry and medium was taken: the external
    iteration."""
    relpath = "gaussian/h2co/OPT_noMO_TD_EI_SP_LINK1.log"
    models, result, out = validated([{"path": relpath, "type": ["opt", "td", "sp"], "reference": True}])
    assert result.ref_log_file_idx == 0
    assert result.data_for_discretization is models[2]
    assert ("OPT_noMO_TD_EI_SP_LINK1.log (step 2) has orbitals at the geometry of the reference, but its SCF energy "
            "differs by 1.75e-03 hartree") in out
    energies = scf_done(relpath)
    # last SCF of the optimization (step 1, line 811), of the external iteration (step 2), of the single point (step 3)
    opt, ei, sp = energies[1], energies[-2], energies[-1]
    assert (opt, ei, sp) == (-114.372578822, -114.370827713, -114.372578822)
    assert abs(ei - opt) > SAME_STATE_SCF_TOLERANCE
    assert models[1].results.wavefunction.total_molecular_energy == ei


def test_orca_single_point_lends_its_orbitals_to_the_optimization():
    """ORCA 7 acetone: OPT_FREQ without orbitals as reference, TD with them at its geometry. Their SCF energies differ by
    5.06e-5 hartree, the noise of the final COSX integration of ORCA with the SCF settings of an optimization and of a
    single point (studies/2026-12-20-reference-tolerance), not another state: the TD lends its orbitals, as before."""
    models, result, out = validated([{"path": "orca7/acetone/OPT_FREQ_noMO.out", "type": ["opt", "freq"], "reference": True},
                                     {"path": "orca7/acetone/TD.out", "type": ["td"]}], solver="orca")
    assert result.ref_log_file_idx == 0 and result.data_for_discretization is models[1]
    gap = abs(models[1].results.wavefunction.total_molecular_energy - models[0].results.wavefunction.total_molecular_energy)
    assert 5e-5 < gap < SAME_STATE_SCF_TOLERANCE
    assert "the grids use TD.out (same charge, multiplicity, geometry, orientation, solvent and SCF energy)" in out
