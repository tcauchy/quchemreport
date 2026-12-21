"""The reference model of a multi-step log file is its optimized ground state, not its first step with orbitals.

Codex review of ce581b5, finding B1 (21/12/2026, fixed with Thomas Cauchy): conformity.reference_model_index took the
first step of the reference entry that had MO coefficients, whatever its type, so that the single point of an ion in the
file of the optimization became the reference (its charge, formula, geometry and orbitals), and scanlog.align_atom_order
put the atoms in the order of the first step. The reference is now the step typed opt or freq; its orbitals come from a
log of the same state (conformity.select_reference_data). The files of two of these tests are made by joining two real,
unmodified logs of tests/data, as Codex did; the third is a real Link1 file (Slurm job 65961, tests/data/README.md).
"""
import contextlib
import io
import os
import re
import shutil
import tempfile
from types import SimpleNamespace

import pytest

from quchemreport.config.config import Config
from quchemreport.data_enrichment import compute, reactivity
from quchemreport.data_enrichment.compute_flags import ComputeFlags
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.quality_check_engine import conformity
from quchemreport.utility_services.computed_data import init_computed_data
from quchemreport.utility_services.parameters import DEFAULT_NPROC
from quchemreport.utility_services.units import EV_PER_HARTREE
from tests.datafiles import log
from tests.helpers import report_config

# Final SCF energies printed in the logs (hartree): gaussian/h2co/OPT.log ("SCF Done", charge 0) and SPplus.log (charge +1);
# their difference is the ionization energy of the neutral molecule, 10.663 eV
E_OPT, E_CATION = -114.368032201, -113.976159522
IONIZATION_EV = (E_CATION - E_OPT) * EV_PER_HARTREE


def joined(tmp, name, *relpaths):
    """One file made of the given real logs of tests/data, one after the other (a multi-step file, as Codex made it)."""
    path = os.path.join(tmp, name)
    with open(path, "wb") as out:
        for relpath in relpaths:
            with open(log(relpath), "rb") as src:
                shutil.copyfileobj(src, out)
    return path


def run(entries, solver="gaussian"):
    """The logs read as the program reads them (Config, process_logfile_list, conformity.tests), then the conceptual DFT
    indices of the chosen reference; returns the models, the validated data, the computed data and the console output."""
    config = Config(**report_config(entries, solver))
    out = io.StringIO()
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        models = process_logfile_list(config, tmp)[1]
        validated = conformity.tests(models, config)
        cd = init_computed_data(len(models))
        cd.metadata.log_files = [m.metadata.log_file for m in models]
        cd.metadata.ref_log_file_idx = validated.ref_log_file_idx
        compute.extract_simple_data(models, models[validated.ref_log_file_idx], cd)
        flags = ComputeFlags(**{k: False for k in ComputeFlags.__dataclass_fields__})
        flags.compute_CDFT_global_indices = True
        reactivity.compute_reactivity(cd, validated, validated.data_for_discretization, models, flags, 0.3,
                                      nproc=DEFAULT_NPROC)
    return models, validated, cd, out.getvalue()


def test_cation_before_the_optimization_in_one_file_is_not_the_reference():
    """Codex's first case: h2co SPplus then OPT in one file, typed [sp, opt]. Until 21/12/2026 the cation (step 1, the
    first with orbitals) was the reference: formula CH2O+, and the neutral optimization taken as the anion, so that the
    ionization energy of the neutral was given as an electron affinity (A = 10.663 eV, I none)."""
    with tempfile.TemporaryDirectory() as tmp:
        path = joined(tmp, "SPplus_OPT.log", "gaussian/h2co/SPplus.log", "gaussian/h2co/OPT.log")
        models, validated, cd, _ = run([{"path": path, "type": ["sp", "opt"], "reference": True}])
    ref = models[validated.ref_log_file_idx]
    assert ref.metadata.log_file == "SPplus_OPT.log (step 2)" and ref.comp_details.general.job_type == ["opt"]
    assert validated.charge_ref == 0 and cd.molecule.formula == "CH2O"
    assert validated.data_for_discretization is ref
    assert cd.results.wavefunction.I == pytest.approx(IONIZATION_EV, abs=1e-6)
    assert cd.results.wavefunction.A is None


def test_orca_optimization_without_orbitals_then_cation():
    """Codex's second case, in the intended order: ORCA acetone OPT_FREQ without orbitals, then the cation single point
    with them, typed [opt, sp]. Until 21/12/2026 the cation was the reference (charge +1, its orbitals drawn). Now the
    optimization is the reference, and no log of the neutral molecule has orbitals: no grid, with the warning that asks
    for them."""
    with tempfile.TemporaryDirectory() as tmp:
        path = joined(tmp, "OPT_SPplus.out", "orca7/acetone/OPT_FREQ_noMO.out", "orca7/acetone/SPplus.out")
        models, validated, cd, out = run([{"path": path, "type": ["opt", "sp"], "reference": True}], solver="orca")
    ref = models[validated.ref_log_file_idx]
    assert ref.metadata.log_file == "OPT_SPplus.out (step 1)" and validated.charge_ref == 0
    assert cd.molecule.formula == "C3H6O"
    assert validated.data_for_discretization is None
    assert "no log file with MO coefficients and basis set matches the reference" in out
    cation = models[1]
    assert cation.molecule.charge == 1
    expected = (cation.results.wavefunction.total_molecular_energy - ref.results.wavefunction.total_molecular_energy)
    assert cd.results.wavefunction.I == pytest.approx(expected * EV_PER_HARTREE, abs=1e-9)


def scf_done(relpath):
    """The "SCF Done" energies of a Gaussian log, in hartree, read from its text (independent of cclib)."""
    with open(log(relpath)) as fd:
        return [float(x) for x in re.findall(r"SCF Done:\s+E\(\S+\)\s+=\s+(-?\d+\.\d+)", fd.read())]


def test_link1_optimization_without_orbitals_takes_those_of_the_neutral_single_point():
    """Real Link1 file: OPT without pop=full, then the neutral and the cation with it, at the optimized geometry. The
    reference is the optimization (step 1); its orbitals are those of the neutral single point (step 2, same charge,
    multiplicity, geometry, medium and SCF energy); the cation (step 3) gives the ionization energy. Until 21/12/2026 the
    neutral single point was the reference, a single point standing for the optimized ground state."""
    relpath = "gaussian/h2co/OPT_noMO_SP_SPplus_LINK1.log"
    models, validated, cd, out = run([{"path": relpath, "type": ["opt", "sp", "sp"], "reference": True}])
    names = [m.metadata.log_file for m in models]
    assert names == [f"OPT_noMO_SP_SPplus_LINK1.log (step {k})" for k in (1, 2, 3)]
    assert validated.ref_log_file_idx == 0 and models[0].comp_details.general.job_type == ["opt"]
    assert validated.data_for_discretization is models[1]
    assert "the reference log has no MO coefficients or basis set; the grids use OPT_noMO_SP_SPplus_LINK1.log (step 2)" in out
    energies = scf_done(relpath)
    # the last SCF of the optimization, the neutral and the cation: those of the separate OPT and SPplus logs
    assert energies[-3:] == [E_OPT, E_OPT, E_CATION]
    assert cd.results.wavefunction.I == pytest.approx(IONIZATION_EV, abs=1e-6)


def test_atoms_are_put_in_the_order_of_the_optimization_step():
    """scanlog.align_atom_order: a file with the cation in another atom order (gaussian/h2co/SPplus_permuted: O H C H, at
    the OPT geometry) before the optimization (C O H H), typed [sp, opt]. Until 21/12/2026 the atoms of every log were put in
    the order of the first step, the cation; now in that of the optimization, as is the separate FREQ log."""
    with tempfile.TemporaryDirectory() as tmp:
        path = joined(tmp, "SPplus_permuted_OPT.log", "gaussian/h2co/SPplus_permuted.log", "gaussian/h2co/OPT.log")
        config = Config(**report_config([{"path": path, "type": ["sp", "opt"], "reference": True},
                                         {"path": "gaussian/h2co/FREQ.log", "type": ["freq"]}]))
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            models = process_logfile_list(config, tmp)[1]
    assert [list(m.molecule.atoms_Z) for m in models] == [[6, 8, 1, 1]] * 3
