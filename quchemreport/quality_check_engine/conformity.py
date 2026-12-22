#-*- coding: utf-8 -*-

"""Conformity tests of the log files and choice of the reference log.

A report describes one molecule (one conformer) at one level of theory. The tests check that the
log files given in the YAML file are consistent with this: same program, same formula, same
functional (with its dispersion correction) and basis set, same implicit solvent (or gas
phase), same geometry for the ground state calculations (nuclear repulsion energy), same charge
and multiplicity apart from the single points of the cation and anion, and at least one
optimization or frequency calculation of the ground state. A failed test prints the values that
differ, log file by log file, and what to change, and stops the program (ConformityError, printed
by cli.py).

The reference log (``reference: true`` in the YAML file, or without it the entry chosen by
config.Config.choose_reference) is then checked, with the model whose orbitals the grids of the ground state use
(MO, MEP, Fukui; select_reference_data): it must have the basis set and the MO coefficients, or the pictures of the
ground state are skipped. A TD uses only its own orbitals (data_enrichment.excited_states._td_orbitals). The result
is a ValidatedData object.

Optimized excited states (types opt_es, freq_es) have another geometry and are left out of the
ground-state geometry test; the calculations at their geometry (td_es, sp_es) must be at the geometry of
one of them, and none of these types at that of the ground state (check_excited_state_geometries).
Single points (type sp) are left out of the charge and multiplicity tests.
"""

from dataclasses import dataclass
from typing import List

from quchemreport.config.config import Config, TESTED_PROGRAMS
from quchemreport.utility_services.log_data import EXCITED_GEOMETRY_TYPES, LogData, level_of_theory, program_version_label
from quchemreport.utility_services.errors import QuchemreportError
import numpy as np

from quchemreport.utility_services.geometry import same_geometry, superposition_rmsd
from quchemreport.utility_services.parameters import SAME_CONFORMER_RMSD, SAME_STATE_SCF_TOLERANCE
from quchemreport.utility_services.validated_data import ValidatedData
from quchemreport.utility_services import messages
from quchemreport.utility_services.naming import emitting_state_index

class ConformityError(QuchemreportError):
    """The log files do not form one report (cli.py prints the message and exits with status 1).
    The tests printed "ERROR: ..." and called sys.exit(1) until 06/12/2026 (review step 11)."""


# Messages of the failed tests (review step 11, Thomas Cauchy's decision of 06/12/2026): written
# for chemists, they give the value of each log file and what to change in the YAML file or the
# calculations; the values were printed as bare Python lists before, above a generic sentence
# ("You need to provide a set of logfiles for a unique conformer : Too many different formulas").
REPORT_THE_BUG = "This is unexpected: please send the YAML file and the log files to the developers."


def _per_log(data: "ExtractedData", values: list) -> str:
    """One line per parsed model: its log file (with the step of a multi-step log) and its value."""
    return "\n".join(f"  {model.metadata.log_file}: {value}"
                     for model, value in zip(data.list_data_models, values))


@dataclass
class ExtractedData:
    """Values of all the parsed models gathered for the conformity tests.

    Lists have one value per model, in the order of the parsed models, except those whose
    name says which models they keep: ``nres_noES`` (no optimized excited state),
    ``charges_noSP`` / ``multiplicities_noSP`` (no single point), ``charges_SP``.
    ``formulas_nocharges`` are the formulas without the charge signs that
    molecule_graph.formula appends (as Open Babel did). ``solvents`` are the descriptions of
    scanlog.solvent_description ("none (gas phase)", "water (SMD-IEFPCM, dielectric constant
    78.36)"). ``program_versions`` are the program and version as the report writes them
    (log_data.program_version_label, "ORCA 6.1.0"); a step without a version takes the version of
    another step of its log file (Gaussian prints it in the first step only), else "unknown".
    """
    nb_files: int
    packages: List[str]
    program_versions: List[str]
    formulas: List[str]
    formulas_nocharges: List[str]
    functionals: List[str]
    basis_sets: List[str]
    solvents: List[str]
    ao_names: List[List[str]]
    MO_coeff: List[List[List[float]]]
    job_types: List[List[str]]
    nres: List[float]
    nres_noES: List[float]
    charges: List[int]
    charges_noSP: List[int]
    charges_SP: List[int]
    multiplicities: List[int]
    multiplicities_noSP: List[int]
    list_data_models: List[LogData]

@dataclass
class ReferenceData:
    """Data of the model used for the grid computations (see select_reference_data).

    ``data_for_discretization`` is that model (None when no log has the basis set and the
    MO coefficients); the other fields are its charge, multiplicity, MO coefficients, basis
    set, atomic orbital names and program.
    """
    charge_ref: int
    multiplicity_ref: int
    MO_coeff_ref: List
    basis_sets_ref: List
    ao_names_ref: List
    package_ref: str
    data_for_discretization: object


def formula_without_charge(formula: str) -> str:
    """The formula without its charge signs: molecule_graph.formula writes one sign per unit
    (C4H7NO+, C4H7NO--, C4H7NO+++), and no element symbol contains "+" or "-", so stripping them is
    right for every charge, whatever the charge read.

    Why (known error OB1, fixed 15/12/2026): until then extract_data_models removed as many signs as
    the charge has characters when written in digits ("+2" -> 2 signs), right for |charge| <= 2 only:
    a trication C4H7NO+++ became C4H7NO+, and a set mixing an ion of charge 3 or more with another
    charge (a trication complex with its Fukui single points at 2+ and 4+) stopped on "not all of the
    same molecule". Test on real logs: tests/test_formula_charge.py (H2O at charges +3 and -3)."""
    return formula.rstrip("+-")


def extract_data_models(list_data_models: List[LogData]):
    """Gather the values of the parsed models needed by the conformity tests.

    Parameters
    ----------
    list_data_models : list of LogData
        Parsed models, in the order of the YAML file (several per multi-step log file).

    Returns
    -------
    ExtractedData
        The values to compare. Functionals are given with their dispersion correction
        (log_data.level_of_theory), so that B3LYP and B3LYP + D3(BJ) differ, and the method of a log without a functional.
    """
    packages = []
    program_versions = []
    formulas = []
    functionals = []
    ao_names = []
    basis_sets = []
    solvents = []
    MO_coeff = []
    job_types = []
    nres = []
    charges = []
    multiplicities = []

    nres_noES = []
    charges_noSP = []
    charges_SP = []
    multiplicities_noSP = []
    
    # Create list of key values for conformity tests
    for data_model in list_data_models: 
        data_model: LogData = data_model
        packages.append(data_model.comp_details.general.package.lower())
        program_versions.append(program_version_label(data_model.comp_details.general.package,
                                                      data_model.comp_details.general.package_version)
                                if data_model.comp_details.general.package_version is not None else None)
        formulas.append(data_model.molecule.formula)
        nres.append(data_model.results.geometry.nuclear_repulsion_energy_from_xyz)
        
        # TODO : Check if logic is correct (Jobtypes with only ES or jobtypes among wich ES is present)
        if EXCITED_GEOMETRY_TYPES & set(data_model.comp_details.general.job_type):
            messages.info('Detected optimized excited state in :', data_model.metadata.log_file)
        else :
            nres_noES.append(data_model.results.geometry.nuclear_repulsion_energy_from_xyz)
            
        # Level of theory (log_data.level_of_theory): the functional with its dispersion correction
        # (B3LYP and B3LYP + D3(BJ) must not be mixed), or the method without a functional (HF, MP2,
        # CCSD(T)). A log without either reaches this test only when it is the only log file of the
        # YAML file (scanlog.process_logfile): its steps then share that label.
        level = level_of_theory(data_model.comp_details.general)
        functionals.append(level if level is not None else LEVEL_NOT_READ)
            
        solvents.append(data_model.comp_details.general.solvent)

        # basis sets, ao_names and MO coeffs are not mandatory but necessary for the discretization process
        if data_model.comp_details.general.basis_set != None:
            basis_sets.append(data_model.comp_details.general.basis_set)
        if data_model.comp_details.general.ao_names != None:
            ao_names.append(data_model.comp_details.general.ao_names)
        
        if data_model.results.wavefunction.MO_coefs != None:
            MO_coeff.append(data_model.results.wavefunction.MO_coefs) 
        else: 
            MO_coeff.append([])   # Problem we would like to add N/A is no MO to keep the same index hax jf[i] but test on len after   
            
        jt = data_model.comp_details.general.job_type
        charges.append(data_model.molecule.charge)
        if ('sp' not in jt):
            charges_noSP.append(data_model.molecule.charge)
        if ('sp' in jt):
            charges_SP.append(data_model.molecule.charge)
        job_types.append(jt) 
        
        multiplicities.append(data_model.molecule.multiplicity)
        if ('sp' not in jt):
            multiplicities_noSP.append(data_model.molecule.multiplicity)
            
    # A step of a multi-step log file has the version of its file: Gaussian prints the version once,
    # in the header of the first step, so cclib reads none in the steps after a Link1 (found on
    # 12/12/2026 by the snapshots hcn_ts and camphor_g09: "OPT_FREQ.log (step 2): unknown" gave a
    # wrong warning of mixed versions). "unknown" only when no step of the file has a version.
    file_versions = {}
    for data_model, version in zip(list_data_models, program_versions):
        if version is not None and data_model.metadata.config_idx is not None:
            file_versions.setdefault(data_model.metadata.config_idx, version)
    program_versions = [version if version is not None
                        else file_versions.get(data_model.metadata.config_idx, "unknown")
                        if data_model.metadata.config_idx is not None else version or "unknown"
                        for data_model, version in zip(list_data_models, program_versions)]

    # The ions of the single points must compare equal to the neutral molecule (formula_without_charge)
    formulas_nocharges = [formula_without_charge(formula) for formula in formulas]

    return ExtractedData(
        nb_files=len(list_data_models),
        packages=packages,
        program_versions=program_versions,
        formulas=formulas,
        formulas_nocharges=formulas_nocharges,
        functionals=functionals,
        basis_sets=basis_sets,
        solvents=solvents,
        ao_names=ao_names,
        MO_coeff=MO_coeff,
        job_types=job_types,
        nres=nres,
        nres_noES=nres_noES,
        charges=charges,
        charges_noSP=charges_noSP,
        charges_SP=charges_SP,
        multiplicities=multiplicities,
        multiplicities_noSP=multiplicities_noSP,
        list_data_models=list_data_models,
    )

def check_package(data: ExtractedData, config: Config):
    """Stop the program if the log files come from several programs.

    A program different from ``program`` of the YAML file only gives a warning.

    Parameters
    ----------
    data : ExtractedData
    config : Config
    """
    packages = data.packages

    if not packages:
        raise ConformityError("No calculation could be read from the log files of the YAML file.")
    if any(pk != packages[0] for pk in packages[1:]):
        raise ConformityError(
            "The log files come from different programs:\n" + _per_log(data, packages) + "\n"
            "A report combines the calculations of one program: remove the log files of the other "
            "programs from the YAML file.")

    if packages[0] != config.program:
        messages.warning(f"the log files were computed with {packages[0]}, but the YAML file says "
                         f"program: {config.program}. Set program: {packages[0]}.")
    if str(packages[0]).lower() not in TESTED_PROGRAMS:
        messages.warning(f"the logs of {packages[0]} are read by cclib but QuChemReport is tested with Gaussian "
                         "and ORCA only: check the report against the logs (docs/capabilities.md).")
        

def check_program_version(data: ExtractedData, enabled: bool) -> None:
    """Compare the program versions of the log files (run after check_package: one program).

    Versions are compared through the labels of the report (log_data.program_version_label), so
    that ORCA '6.1.0.post0' and '6.1.0' are one version, and the full version is compared (ORCA
    7.0.0 and 7.0.1 differ; Gaussian 09 revisions D.01 and E.01 differ). With several versions, a
    warning lists the version of each log, or the program stops when ``enabled``
    (quality_control.checks.program_version, false by default). A log whose version cclib does not
    read counts as the version "unknown".

    Why (Thomas Cauchy, 12/12/2026, after ORCA 7.0 was installed beside ORCA 6.1 on the cluster):
    a program can change its defaults between versions, and a report mixing versions combines
    values computed differently. Measured on acetone (studies/2026-11-27-calibrations/orca7/FINDINGS.md, job
    62831): the ORCA 7.0 logs give the same report as the ORCA 6.1 logs within numerical noise,
    except the spin-orbit couplings (SOMF default of ORCA 7.0: phosphorescence lifetime 0.4 %
    different). Hence a warning by default, not a stop. Before this check, a mixture went through
    without a message (the report showed the version of each log in its computational details).

    Parameters
    ----------
    data : ExtractedData
    enabled : bool
        Stop the program when the versions differ (otherwise a warning).

    Raises
    ------
    ConformityError
        Several versions and ``enabled`` (cli.py prints the message and exits with status 1).
    """
    versions = sorted(set(data.program_versions))
    if len(versions) <= 1:
        messages.info("\tDetected program version:                        ... ", versions[0] if versions else None)
        messages.info("\tSame program version for all logfiles:           ...  Test OK")
        return
    listing = _per_log(data, data.program_versions)
    if enabled:
        raise ConformityError(
            "The log files were computed with different versions of the program:\n" + listing + "\n"
            "Provide log files computed with the same version, or set quality_control: checks: "
            "program_version: false in the YAML file to accept the mixture.")
    messages.warning("the log files were computed with different versions of the program:\n" + listing + "\n"
                     "A version can change the defaults of the program (ORCA 7.0: spin-orbit operator), "
                     "so the report combines values computed differently. Set quality_control: checks: "
                     "program_version: true in the YAML file to stop in this case.")


def check_formula(data: ExtractedData):
    """Stop the program if the log files are not of the same molecule (formula without charge).

    Parameters
    ----------
    data : ExtractedData
    """
    # Checking if data_models has more than 1 file in order to process parenting and uniformity test
    if (data.nb_files) < 1 :
        return
    
    # Test on cleaned formulas. There should be only one value
    if (len(set(data.formulas_nocharges))) > 1:
        raise ConformityError(
            "The log files are not all of the same molecule (formula without the charge):\n"
            + _per_log(data, data.formulas_nocharges) + "\n"
            "A report describes one molecule: remove the log files of the other molecules from the "
            "YAML file.")
    elif (len(set(data.formulas_nocharges))) == 1: 
        messages.info("\tDetected formula:                                ... ", ", ".join(sorted(set(map(str, data.formulas_nocharges)))))
        messages.info("\tSame formula for all logfiles:                   ...  Test OK")
    elif (len(set(data.formulas_nocharges))) == 0:
        raise ConformityError("No molecular formula could be read from the log files. " + REPORT_THE_BUG)


# Label of a log whose functional and method are not read (log_data.level_of_theory is None)
LEVEL_NOT_READ = "level of theory not read"


def _basis_set_differences(data: ExtractedData) -> List[str]:
    """Why the log files do not share one basis set (empty when they do).

    Three comparisons, each between the logs that give the value (Thomas Cauchy, 14/12/2026, audit F-SCI-1;
    docs/decisions/2026-12-14-basis-set-check.md):

    1. the number of basis functions (cclib nbasis, read in every log of the probe, 160 steps): it tells the
       5D / 6D variants apart, which the printed basis set does not (cclib's gbasis does not record pure or
       Cartesian functions: Gaussian 6-31G(2df) 5D10F, 62 functions, and 6D7F, 60, have the same printed basis);
       one molecule (the report checks one formula) with one basis set has one number of functions;
    2. the printed basis set (exponents and coefficients, as before), between the logs that print it;
    3. the name of the basis set (cclib metadata, compared in lower case), only for a pair of logs of which one
       at least does not print its basis set: two printed basis sets decide by themselves, whereas their names
       can be synonyms (ORCA gives the keyword as typed: 6-31G* and 6-31G(d)). A missing name (Gaussian Gen,
       pseudo=read) is not compared.

    Before 14/12/2026 only 2 was done: a log without gfprint / Print[P_Basis] escaped the check (B3LYP/SVP with
    B3LYP/6-31G(d) passed, 24 and 19 functions), and so did a 5D log among 6D logs.
    """
    generals = [model.comp_details.general for model in data.list_data_models]
    reasons = []
    sizes = {g.basis_set_size for g in generals if getattr(g, "basis_set_size", None)}
    if len(sizes) > 1:
        reasons.append("different numbers of basis functions")
    printed = {g.basis_set for g in generals if getattr(g, "basis_set", None) is not None}
    if len(printed) > 1:
        reasons.append("different basis sets printed in the logs")
    for i, a in enumerate(generals):
        for b in generals[i + 1:]:
            names = [getattr(g, "basis_set_name", None) for g in (a, b)]
            both_printed = all(getattr(g, "basis_set", None) is not None for g in (a, b))
            if all(names) and not both_printed and names[0].lower() != names[1].lower():
                reasons.append("different basis set names (a log does not print its basis set)")
                return reasons
    return reasons


def check_theory(data: ExtractedData):
    """Stop the program if the log files mix levels of theory (functionals, methods) or basis sets.

    The functional includes its dispersion correction (``B3LYP + D3(BJ)``), so that
    calculations with and without dispersion are not mixed; a log without a functional is
    compared by its method (HF, MP2, CCSD(T): log_data.level_of_theory). The basis sets are compared by
    _basis_set_differences: number of basis functions, printed basis set, and name when a log
    does not print its basis set.

    Parameters
    ----------
    data : ExtractedData
    """
    basis_reasons = _basis_set_differences(data)
    if (len(set(data.functionals)) > 1) or basis_reasons:
        levels = []
        for model, functional in zip(data.list_data_models, data.functionals):
            general = model.comp_details.general
            name = general.basis_set_name or "basis set name not found in the log"
            size = f" ({general.basis_set_size} basis functions)" if general.basis_set_size else ""
            levels.append(f"{functional} / {name}{size}")
        why = f" ({'; '.join(basis_reasons)})" if basis_reasons else ""
        raise ConformityError(
            "The log files were not computed at the same level of theory (functional with its "
            f"dispersion correction, or method without a functional, and basis set){why}:\n"
            + _per_log(data, levels) + "\n"
            "A report compares calculations at one level of theory: recompute the log files that "
            "differ with the functional (or method), dispersion correction and basis set of the others.")
    else:
        messages.info("\tDetected number of basis sets:                   ... ", len(set(data.basis_sets)))
        # one name per functional, not one per log (8 times PBE1PBE for h2co until 07/12/2026)
        messages.info("\tDetected functionals:                            ... ", ", ".join(sorted(set(map(str, data.functionals)))))
        messages.info("\tSame functional and basis set for all logfiles:  ...  Test OK")


def check_solvent(data: ExtractedData, enabled: bool) -> None:
    """Compare the implicit solvent (or gas phase) of the log files.

    Two media differ when the solvent, the model or the dielectric constant (2 decimals) differ:
    water with SMD and water with IEFPCM give different energies. With several media, the
    program stops when ``enabled`` (quality_control.checks.solvent, true by default) and
    prints a warning otherwise: the user accepts the mixture, which must still be visible
    because the CDFT indices, Fukui functions and energies then combine several media.

    Why it stops by default (04/12/2026, Thomas Cauchy; docs/decisions/2026-12-04-solvent-consistency.md):
    on formaldehyde with a gas-phase reference and ions in water, I moves by the solvation
    energy of the neutral (-0.05 eV with SMD, -0.15 eV with CPCM) and A by its opposite, the condensed f+
    of O by up to 0.09 e and the Fukui grids by 0.13 to 0.18 e (integral of |difference|):
    more than the solvent effect itself (0.06 to 0.10 e between the gas and water grids).

    A log whose input asks for a solvent that cclib does not read has an unknown medium
    (scanlog.solvent_description): a warning names it, and the report shows "unknown" (audit point
    A1, 06/12/2026). Unknown media are compared like the others, through their input keyword.
    Checked with Gaussian 09 and ORCA 6.1 only, the other programs are to be confirmed.

    Parameters
    ----------
    data : ExtractedData
    enabled : bool
        Stop the program when the media differ (otherwise a warning).

    Raises
    ------
    ConformityError
        Several media and ``enabled`` (cli.py prints the message and exits with status 1).
    """
    for model, medium in zip(data.list_data_models, data.solvents):
        if model.comp_details.general.solvent_reaction_field == "unknown":
            messages.warning(
                f"the medium of {model.metadata.log_file} is {medium}: cclib does not read this solvent "
                "model, and the report shows the medium as unknown. Check in the log which solvent model "
                "was applied: a program can also ignore a keyword (ORCA 6.1 with DDCOSMO).")
    media = sorted(set(data.solvents))
    if len(media) <= 1:
        messages.info("\tDetected solvent:                                ... ", media[0] if media else None)
        messages.info("\tSame solvent for all logfiles:                   ...  Test OK")
        return
    messages.info("\tDetected solvents:                               ... ", len(media))
    for model, medium in zip(data.list_data_models, data.solvents):
        messages.info(f"\t\t{model.metadata.log_file}: {medium}")
    if enabled:
        raise ConformityError(
            "The log files were computed in different media (listed above). Provide log files computed "
            "in the same medium (same solvent, solvation model and dielectric constant, or all in the gas "
            "phase), or set quality_control: checks: solvent: false in the YAML file to accept the mixture.")
    messages.warning("the log files were computed in different media (quality_control.checks.solvent: false). "
          "Energies, CDFT indices and Fukui functions combining logs of different media mix the media.")


# Relative tolerance on the nuclear repulsion energy (NRE) of a same geometry. The NRE is
# computed from coordinates rounded to 1e-5 A: a rotated copy of the same geometry
# (other orientation) changes it by up to ~1.3e-6 (relative), a 0.001 A change of
# one bond length by >= 1.6e-5 (azulene, C10H4Br2O2S2, phenanthrene).
NRE_RTOL = 5e-6


def same_nre(a, b, rtol=NRE_RTOL):
    """Whether two nuclear repulsion energies are those of the same geometry.

    Parameters
    ----------
    a, b : float or None
        Nuclear repulsion energies (None: not the same).
    rtol : float, optional
        Relative tolerance, NRE_RTOL by default (see its comment for the values).

    Returns
    -------
    bool
    """
    return a is not None and b is not None and abs(a - b) <= rtol * max(abs(a), abs(b))


def check_nuclear_repulsion(data: ExtractedData):
    """Stop the program if the ground state calculations are not at the same geometry.

    The geometry is compared through the nuclear repulsion energy, which does not depend on
    the orientation, then by superposition (check_same_conformer); optimized excited states
    are left out.

    Parameters
    ----------
    data : ExtractedData
    """
    nres = [nre for nre in data.nres_noES if nre is not None]
    # The compared values in quchemreport.log (audit point E4, 07/12/2026): a check that passes
    # said only "Test OK", so that how close the logs were could not be read afterwards
    for model, nre in zip(data.list_data_models, data.nres):
        messages.debug(f"Nuclear repulsion energy of {model.metadata.log_file}: "
                       + ("not read" if nre is None else f"{nre:.6f} hartree"))
    if nres and not same_nre(min(nres), max(nres)):
        values = []
        for model, nre in zip(data.list_data_models, data.nres):
            value = "not read" if nre is None else f"{nre:.6f}"
            if EXCITED_GEOMETRY_TYPES & set(model.comp_details.general.job_type):
                value += " (optimized excited state, not compared)"
            values.append(value)
        raise ConformityError(
            "The ground state log files are not at the same geometry (nuclear repulsion energy, in "
            "hartree):\n" + _per_log(data, values) + "\n"
            "A report describes one conformer: compute the frequencies, single points and excited "
            "states at the optimized geometry of the ground state (Gaussian geom=check, ORCA "
            "* xyzfile). The optimized excited states have their own geometry and are not compared.")
    check_same_conformer(data.list_data_models)
    check_excited_state_geometries(data)
    messages.info("\tSame conformer for all logfiles:                 ...  Test OK")


def check_same_conformer(models: List[LogData]) -> None:
    """Stop the program if two ground-state logs are not the same conformer, by superposition.

    Each log (optimized excited states left out) is superimposed on the first one by rotation
    (geometry.superposition_rmsd, atoms in the same order): same conformer when the RMSD is below
    parameters.SAME_CONFORMER_RMSD. Otherwise, a small RMSD after a reflection means the mirror
    image (other enantiomer), else another conformer. Logs of the same conformer whose atoms
    are listed in another order were put in the order of the reference when they were read
    (scanlog.align_atom_order).

    Why (06/12/2026, audit point A2, the maintainer's decision: stop in both cases): the nuclear
    repulsion energy depends only on the interatomic distances, so a geometry and its mirror image
    have the same one. A TD of HCFClBr on the mirror image (tests/data gaussian/hcfclbr/TD_mirror)
    passed the check with rotatory strengths of opposite sign (0.641 -> -0.641...): the CD and CPL
    of the other enantiomer next to the pictures of the reference. Among 1094 pairs of distinct
    MMFF conformers of 13 flexible molecules, one (1,3-butanediol, 0.35 A apart) also has the same
    nuclear repulsion energy within its tolerance (validation point_A2/FINDINGS.md).

    Parameters
    ----------
    models : list of LogData

    Raises
    ------
    ConformityError
        Other atom order, mirror image or other conformer.
    """
    ground = [m for m in models if not EXCITED_GEOMETRY_TYPES & set(m.comp_details.general.job_type or [])
              and m.results.geometry.elements_3D_coords is not None]
    if len(ground) < 2:
        return
    for model in ground[1:]:
        _same_conformer_or_stop(model, ground[0], "the reference")


def _same_conformer_or_stop(model: LogData, first: LogData, whose: str) -> None:
    """Stop the program unless ``model`` is the conformer of ``first`` by superposition (check_same_conformer); ``whose``
    names the geometry to compute it from in the messages ("the reference", "the optimized excited state")."""
    target = np.asarray(first.results.geometry.elements_3D_coords, dtype=float).reshape(-1, 3)
    names = f"{model.metadata.log_file} and {first.metadata.log_file}"
    if list(model.molecule.atoms_Z) != list(first.molecule.atoms_Z):
        # scanlog.align_atom_order has put the atoms of the same conformer in the order of the
        # reference: these could not be matched (other bonds, other conformer or mirror image)
        raise ConformityError(
            f"The atoms of {names} are not in the same order (same formula), and they could not be "
            "matched: the bonds or the geometry differ (other conformer, mirror image). Compute the "
            f"log from the geometry of {whose} (Gaussian geom=check, ORCA * xyzfile).")
    source = np.asarray(model.results.geometry.elements_3D_coords, dtype=float).reshape(-1, 3)
    rmsd = superposition_rmsd(source, target)
    messages.debug(f"RMSD of {names} after superposition: {rmsd:.4f} A (same conformer below "
                   f"{SAME_CONFORMER_RMSD} A)")
    if rmsd <= SAME_CONFORMER_RMSD:
        return
    mirror = superposition_rmsd(source, target, mirror=True)
    if mirror <= SAME_CONFORMER_RMSD:
        raise ConformityError(
            f"The geometry of {model.metadata.log_file} is the mirror image of that of "
            f"{first.metadata.log_file} (the other enantiomer; RMSD {mirror:.4f} A after a reflection, "
            f"{rmsd:.3f} A without): its rotatory strengths, CD and CPL have the opposite sign. "
            f"Compute it from the geometry of {whose} (Gaussian geom=check, ORCA * xyzfile).")
    raise ConformityError(
        f"{names} have the same nuclear repulsion energy but are not the same conformer: RMSD "
        f"{rmsd:.3f} A after superposition (same conformer below {SAME_CONFORMER_RMSD} A). A report "
        f"describes one conformer: compute every log from the geometry of {whose} (Gaussian "
        "geom=check, ORCA * xyzfile).")


# Types whose geometry is that of an optimized excited state (log_data.EXCITED_GEOMETRY_TYPES): the optimization and its
# frequencies, and the calculations done at that geometry
OPTIMIZED_EXCITED_TYPES = {"opt_es", "freq_es"}


def check_excited_state_geometries(data: ExtractedData) -> None:
    """Stop the program if a log of an excited-state type is at the geometry of the ground state, or if a calculation at
    the geometry of an optimized excited state (td_es, sp_es) is not at the geometry of an opt_es or freq_es log.

    Why (18/12/2026, audit finding F-SCI-6, part D, Thomas Cauchy's request): the energies of these logs are combined as
    those of one optimized state (data_enrichment.relaxed_states), and nothing else checks their geometry. Measured on the
    acetaldehyde logs of tests/data before this check: the TD at the ground-state geometry declared td_es gave a row S1
    with a vertical emission equal to the absorption, 4.377 eV, and a Stokes shift of 0, without a message; a td_es log
    without its optimization gave an "adiabatic" energy (3.969 eV) from a single point whose geometry nothing showed to be
    a minimum. Same comparison as the ground-state logs: nuclear repulsion energy (same_nre), then superposition (a
    mirror image would give a CPL of the opposite sign).

    Parameters
    ----------
    data : ExtractedData
    """
    models, nres = data.list_data_models, data.nres
    ground = [nre for nre in data.nres_noES if nre is not None]       # one geometry (check_nuclear_repulsion)
    optimized = [k for k, m in enumerate(models)
                 if OPTIMIZED_EXCITED_TYPES & set(m.comp_details.general.job_type or []) and nres[k] is not None]
    for k, model in enumerate(models):
        jobs = set(model.comp_details.general.job_type or [])
        if not EXCITED_GEOMETRY_TYPES & jobs or nres[k] is None:
            continue
        name, types = model.metadata.log_file, ", ".join(sorted(jobs & EXCITED_GEOMETRY_TYPES))
        if ground and same_nre(nres[k], ground[0]):
            raise ConformityError(
                f"{name} has the type {types} (geometry of an optimized excited state), but it is at the geometry "
                f"of the ground state (nuclear repulsion energy {nres[k]:.6f} hartree, as the reference). A TD at "
                "this geometry is the absorption, type td; a single point, type sp.")
        if OPTIMIZED_EXCITED_TYPES & jobs:
            continue
        same = [j for j in optimized if same_nre(nres[j], nres[k])]
        if not same:
            known = "; ".join(f"{models[j].metadata.log_file}: {nres[j]:.6f}" for j in optimized) or "none"
            raise ConformityError(
                f"{name} has the type {types}, but it is not at the geometry of an optimized excited state: its "
                f"nuclear repulsion energy is {nres[k]:.6f} hartree; those of the opt_es and freq_es logs: {known}. "
                "Compute it from the optimized geometry of the excited state (Gaussian geom=check, ORCA * xyzfile), "
                "and give that optimization (type opt_es) in the YAML file.")
        _same_conformer_or_stop(model, models[same[0]], "the optimized excited state")


SINGLE_POINTS_ONLY = (
    "All the log files are single points (type sp). The report needs the optimization "
    "(type opt, or [opt, freq]) of the ground state as reference; single points of the cation "
    "and anion (Fukui functions, CDFT indices) must be computed at this optimized geometry.")


def check_charge(data: ExtractedData):
    """Stop the program if the calculations other than single points have different charges.

    Also stops when all the log files are single points: the report needs the ground state
    optimization as reference (SINGLE_POINTS_ONLY message).

    Parameters
    ----------
    data : ExtractedData
    """
    if (len(set(data.charges_noSP))) > 1:
        values = [f"charge {charge}, type {', '.join(jt)}" for charge, jt in zip(data.charges, data.job_types)]
        raise ConformityError(
            "The log files other than single points do not have the same charge:\n"
            + _per_log(data, values) + "\n"
            "Only the single points (type sp) of the cation and anion, used for the Fukui functions "
            "and CDFT indices, may have another charge: declare them as type: sp in the YAML file, "
            "or remove the log files of another charge.")
    elif  (len (set(data.charges_noSP))) == 0 :
        raise ConformityError(SINGLE_POINTS_ONLY)
    else:
        messages.info("\tSame charge for all logfiles:                    ...  Test OK")
    


def check_multiplicity(data: ExtractedData):
    """Stop the program if the calculations other than single points have different
    multiplicities (several electronic states).

    Parameters
    ----------
    data : ExtractedData
    """
    if (len(set(data.multiplicities_noSP))) > 1:
        values = [f"multiplicity {mult}, type {', '.join(jt)}"
                  for mult, jt in zip(data.multiplicities, data.job_types)]
        raise ConformityError(
            "The log files other than single points do not have the same spin multiplicity:\n"
            + _per_log(data, values) + "\n"
            "A report describes one electronic state of the molecule: its optimization, frequencies "
            "and excited states must have the same multiplicity. Only the single points (type sp) of "
            "the cation and anion may have another one.")
    elif  (len(set(data.multiplicities_noSP))) == 0 :
        raise ConformityError(SINGLE_POINTS_ONLY)
    else:
        messages.info("\tSame multiplicity:                               ...  Test OK")
    


def check_ground_state_presence(data: ExtractedData):
    """Stop the program if no log file is an optimization or a frequency calculation.

    Parameters
    ----------
    data : ExtractedData
    """
    job_types = data.job_types
    has_ground_state = any(
        "opt" in jt or "freq" in jt for jt in job_types
    )

    if not has_ground_state:
        raise ConformityError(
            "None of the log files is an optimization or a frequency calculation of the ground state "
            "(type opt or freq in the YAML file). The report needs the ground state optimization as "
            "reference: add its log file, with reference: true.")
    else:
        messages.info("\tGround State:                                    ...  Test OK")


def run_selected_tests(data: ExtractedData, config: Config):
    """Run the program test, then the tests enabled in ``quality_control.checks``.

    The program version and solvent checks always run: disabled, they warn instead of stopping
    (check_program_version, check_solvent).

    Parameters
    ----------
    data : ExtractedData
    config : Config
    """
    check_package(data, config)
    check_program_version(data, config.quality_control.checks.program_version)
    check_solvent(data, config.quality_control.checks.solvent)

    tests_map = {
        "formula": check_formula,
        "theory": check_theory,
        "nuclear_repulsion": check_nuclear_repulsion,
        "charge": check_charge,
        "multiplicity": check_multiplicity,
        "ground_state_optimization": check_ground_state_presence,
    }

    checks = config.quality_control.checks

    for attr, test_func in tests_map.items():
        if getattr(checks, attr, False):
            test_func(data)
        else:
            # in quchemreport.log always, on the terminal with logging.level debug (until 07/12/2026
            # a note behind a verbose flag set from logging.level: the same, written twice)
            messages.debug(f"check {attr} not done (quality_control: checks: {attr}: false in the "
                           "YAML file).")


def check_emitting_states(list_data_models: List[LogData], config: Config) -> None:
    """Warn once for each optimized excited state whose excited_state_number is not among the
    excited states of its log; the report goes on without the emission part of that log.

    excited_state_number is the rank of the optimized state among all the excited states of the
    log, singlets and triplets together, in increasing energy, as cclib reads them (spin-orbit
    sublevels not counted): 1 for T1 with the test logs (Gaussian td=(triplets,root=1); ORCA
    triplets true, iroot 1, irootmult triplet), but 2 or more for S1 when the TD also computes the
    triplets (naming.emitting_state_index).

    Why here, once (review step 11.3, Thomas Cauchy's decision of 06/12/2026: a warning, not a
    stop): until then the same problem was found in five places (emission spectra, emission EDD,
    emission pictures, emission table, energy of the optimized state), three of them printing
    "Incoherent excited state optimization detected. Problem with root number", and only after
    the grid computations. Those places keep their test, without a message.

    Parameters
    ----------
    list_data_models : list of LogData
    config : Config
    """
    warned = set()
    for model in list_data_models:
        if not any("_es" in job for job in model.comp_details.general.job_type or []):
            continue
        idx = model.metadata.config_idx
        entry = config.logfiles[idx]
        n_states = len(model.results.excited_states.et_energies or [])
        if n_states == 0 and "sp_es" in model.comp_details.general.job_type:    # the ground state at that geometry
            continue
        if idx in warned or emitting_state_index(entry.excited_state_number, n_states) is not None:
            continue
        warned.add(idx)
        messages.warning(
            f"logfiles entry {idx + 1} ({entry.path}): excited_state_number {entry.excited_state_number}, "
            f"but this log has {n_states} excited states: no emission spectrum, emission EDD, emission "
            "table nor energy of the optimized state for it. excited_state_number is the rank of the "
            "optimized state among all the excited states of the log, singlets and triplets together, "
            "in increasing energy.")


def select_reference_log(data: ExtractedData, config: Config):
    """Index, in the YAML file, of the log file marked ``reference: true``.

    The mark is optional: without it, config.Config.choose_reference has already marked an entry of
    type opt or freq (decision D4, 20/12/2026), and a note says so. Stops the program if no log file,
    or more than one, is marked, or if the marked one is not a calculation of the optimized ground
    state (check_reference_type).

    Parameters
    ----------
    data : ExtractedData
    config : Config

    Returns
    -------
    int
        Index of the reference in ``config.logfiles``.
    """
    ref_idx = []
    for idx, logfile in enumerate(config.logfiles):
        if logfile.reference:
            ref_idx.append(idx)

    # Check if there is at least one reference log file
    if (len(ref_idx) == 0):
        raise ConformityError(
            "No log file is marked as reference. Add reference: true to one entry of logfiles in "
            "the YAML file, the ground state optimization.")
    
    # Check if multiple reference log files are specified
    if (len(ref_idx) > 1):
        paths = ", ".join(str(config.logfiles[idx].path) for idx in ref_idx)
        raise ConformityError(
            f"Several log files are marked as reference ({paths}). Keep reference: true on one "
            "entry of logfiles only, the ground state optimization.")

    check_reference_type(config.logfiles[ref_idx[0]])
    if config.reference_automatic:
        entry = config.logfiles[ref_idx[0]]
        messages.note(f"no log file is marked reference: true; {entry.path.name} (type {', '.join(entry.type)}) is the "
                      "reference: its geometry is shown and its orbitals give the pictures. The energies are compared "
                      "with the ground-state log of each use (reference_roles).")
    messages.info("\tReference:                                       ...  Test OK")
    return ref_idx[0]


def check_automatic_reference(data: ExtractedData, config: Config, reference_id: int) -> None:
    """With a reference chosen by quchemreport (no reference: true), stop when the ground-state logs (type opt or freq,
    no excited-state type, charge and multiplicity of the reference) are not one molecule in one medium: the geometry
    shown and the orbitals of the pictures would then depend on the order of the YAML file (decision D4, 20/12/2026).
    With the default checks (nuclear_repulsion, solvent), they already stopped."""
    if not config.reference_automatic:
        return
    models = data.list_data_models
    ref = models[reference_id]
    other = [m for i, m in enumerate(models)
             if set(m.comp_details.general.job_type or []) & REFERENCE_GROUND_TYPES
             and not set(m.comp_details.general.job_type or []) & REFERENCE_EXCLUDED_TYPES
             and data.charges[i] == data.charges[reference_id] and data.multiplicities[i] == data.multiplicities[reference_id]
             and (not same_nre(data.nres[i], data.nres[reference_id])
                  or m.comp_details.general.solvent != ref.comp_details.general.solvent)]
    if other:
        names = ", ".join(m.metadata.log_file for m in [ref] + other)
        raise ConformityError(
            f"No log file is marked reference: true, and the ground-state logs {names} are not at the same geometry "
            "or in the same medium: mark the reference (reference: true on one entry of logfiles).")


# Types of a calculation of the optimized ground state, and types that are not: an excited state
# (opt_es, freq_es, td_es), or the ground state in the frozen field of an excited state at the
# excited geometry (sp_es).
REFERENCE_GROUND_TYPES = {"opt", "freq"}
REFERENCE_EXCLUDED_TYPES = {"opt_es", "freq_es", "td_es", "sp_es"}


def check_reference_type(logfile):
    """Stop the program if the reference is not a calculation of the optimized ground state.

    Why: the reference gives the geometry and the pictures of the report, its multiplicity decides whether a
    fluorescence rate is given, and it wins the ties and disagreements of the other roles (energy zero, zero-point
    energy, neutral molecule of the ions, data_enrichment.reference_roles); until 20/12/2026 its SCF energy was
    also, always, the zero of the adiabatic and 0-0 energies and the N-electron energy of the ions. Until 20/12/2026 only the number
    of references was checked (audit validation/audit_codex_20261219/AUDIT.md, finding A1, reproduced
    with the Gaussian acetone logs of tests/data): with the cation single point SPplus as reference,
    S1 got an adiabatic energy of -5.471 eV and a 0-0 wavelength of -224 nm instead of 3.964 eV and
    317 nm (the shift, -9.435 eV, is minus the ionization energy), and no fluorescence rate (doublet
    reference); with the S1 optimization OPT_ES1 as reference, the adiabatic energy was its own
    vertical emission. The other checks do not catch this: charge and multiplicity are compared
    among the logs that are not single points, and check_ground_state_presence asks for an opt or a
    freq anywhere, not for the reference. Ground-state types (opt, freq) fix charge and multiplicity
    to those of the other optimizations through check_charge and check_multiplicity. Until 20/12/2026
    a list of types with sp exempted every step of its file from these checks, so that a cation single
    point declared [sp, freq] or [opt, sp] passed; since then each step gets its own type, checked
    against what it is (scanlog.step_types), and such a declaration stops at the reading. In a
    multi-step entry the reference model was its first step with orbitals, which could be the single point
    of an ion, until 21/12/2026 (Codex review of ce581b5, finding B1): it is now the step typed opt or
    freq (reference_model_index).

    This narrow rule is a first step (Thomas Cauchy, 20/12/2026); the choice of the log by
    quchemreport for each use of the reference is in data_enrichment.reference_roles (zero-point
    energy, ions and energy zero per medium since 20/12/2026).

    Parameters
    ----------
    logfile : config.LogFile
        The YAML entry marked ``reference: true``.
    """
    types = set(logfile.type)
    if types & REFERENCE_GROUND_TYPES and not types & REFERENCE_EXCLUDED_TYPES:
        return
    raise ConformityError(
        f"The reference ({logfile.path}, type {', '.join(logfile.type)}) is not a calculation of the "
        "optimized ground state. It gives the geometry and pictures of the report and is preferred for the "
        "energy zero of the excited states and the N-electron energy of the ions: put reference: true on the "
        "ground state optimization or "
        "frequency calculation (type opt or freq, without opt_es, freq_es, td_es or sp_es).")


def reference_model_index(data: ExtractedData, config_reference_idx):
    """Index of the reference among the parsed models.

    A log file of the YAML file may give several models (one per step): the reference is the first
    step of the reference log file whose own types are those of the optimized ground state (opt or
    freq, no excited-state type; REFERENCE_GROUND_TYPES), the first of them with MO coefficients when
    one has them. The orbitals of the grids may then come from another log of the same state
    (select_reference_data).

    Why (Codex review of ce581b5, finding B1, fixed 21/12/2026 with Thomas Cauchy): until then the first
    step with MO coefficients was taken, whatever its type, so that the single point of an ion in the
    file of the optimization became the reference: h2co SPplus then OPT in one file, typed [sp, opt],
    gave the formula CH2O+ and the ionization energy of the neutral (10.663 eV) as an electron
    affinity; an ORCA acetone OPT_FREQ without orbitals followed by the cation single point, typed
    [opt, sp], made the cation (charge +1) the reference and drew its orbitals. The identity of the
    molecule (charge, multiplicity, geometry, energies) comes from the step that is the optimized
    ground state; its orbitals are borrowed only from a log of the same state (Thomas Cauchy,
    21/12/2026: "un état fondamental bien décrit avec les bons paramètres"). Test:
    tests/test_reference_step.py.

    Parameters
    ----------
    data : ExtractedData
    config_reference_idx : int
        Index of the reference in the YAML file (select_reference_log).

    Returns
    -------
    int
        Index of the reference model in ``data.list_data_models``.
    """
    steps = [i for i, model in enumerate(data.list_data_models)
             if model.metadata.config_idx == config_reference_idx]
    if not steps:
        raise ConformityError(
            f"The reference log file (entry {config_reference_idx + 1} of logfiles in the YAML file) "
            "gave no calculation that could be read: check this log file.")
    ground = [i for i in steps if set(data.job_types[i] or []) & REFERENCE_GROUND_TYPES
              and not set(data.job_types[i] or []) & REFERENCE_EXCLUDED_TYPES]
    if not ground:
        # Not reached: check_reference_type (or Config.choose_reference) asks the entry for opt or freq, and
        # scanlog.step_types gives each of its types to a step
        raise ConformityError(
            f"No step of the reference log file (entry {config_reference_idx + 1} of logfiles in the YAML file) "
            "is a calculation of the optimized ground state (type opt or freq): check its types. " + REPORT_THE_BUG)
    with_mo = [i for i in ground if len(data.MO_coeff[i]) in (1, 2)]
    return with_mo[0] if with_mo else ground[0]


def select_reference_data(data: ExtractedData, reference_id):
    """Choose the model whose orbitals the grids of the ground state use (MO, MEP, Fukui; a TD uses its own,
    data_enrichment.excited_states._td_orbitals).

    The reference itself is used when it has the MO coefficients and the basis set;
    otherwise the first other model of the same charge, multiplicity, geometry (orientation
    included, see same_geometry), solvent and SCF energy (within SAME_STATE_SCF_TOLERANCE)
    that has them; the level of theory and basis set are those of every log (check_theory).
    When none has them, a warning is printed and the pictures of the ground state are skipped.

    Why the SCF energy (Thomas Cauchy, 21/12/2026, with finding B1 of the Codex review of
    ce581b5): the other conditions do not make the same electronic state. The last SCF of a
    Gaussian external iteration (TD with scrf=externaliteration) at the geometry of the
    reference, in the same solvent, is the ground state in the reaction field of the excited
    state: h2co in water, 1.75e-3 hartree above the optimization (tests/data/gaussian/h2co/
    OPT_noMO_TD_EI_SP_LINK1, step 2); until then its orbitals were drawn as those of the ground
    state. A log that fails on its energy alone is named in a note.

    Parameters
    ----------
    data : ExtractedData
    reference_id : int
        Index of the reference model (reference_model_index).

    Returns
    -------
    ReferenceData
    """
    models = data.list_data_models
    ref_model = models[reference_id]
    charge_ref = data.charges[reference_id]
    multiplicity_ref = data.multiplicities[reference_id]
    solvent_ref = ref_model.comp_details.general.solvent
    package_ref = data.packages[reference_id]

    energy_ref = ref_model.results.wavefunction.total_molecular_energy

    def same_state(i):
        """Whether model i has the orbitals, basis set, charge, multiplicity, geometry and solvent of the reference."""
        general = models[i].comp_details.general
        return (len(data.MO_coeff[i]) in (1, 2)
                and general.basis_set is not None and general.ao_names is not None
                and data.charges[i] == charge_ref
                and data.multiplicities[i] == multiplicity_ref
                and same_geometry(models[i], ref_model)
                and general.solvent == solvent_ref)

    def energy_gap(i):
        """|SCF energy of model i - that of the reference| (hartree), None when one is not read."""
        energy = models[i].results.wavefunction.total_molecular_energy
        return None if energy is None or energy_ref is None else abs(energy - energy_ref)

    def usable(i):
        """same_state, and the same SCF energy for another model than the reference."""
        if not same_state(i):
            return False
        if i == reference_id:
            return True
        gap = energy_gap(i)
        if gap is None or gap > SAME_STATE_SCF_TOLERANCE:
            messages.note(f"{models[i].metadata.log_file} has orbitals at the geometry of the reference, but its SCF energy "
                          + ("is not read" if gap is None else f"differs by {gap:.2e} hartree")
                          + " (another electronic state, or the solvent polarized by an excited state): its orbitals are "
                          "not used for the pictures of the reference.")
            return False
        return True

    data_for_discretization = None
    MO_coeff_ref = []
    basis_sets_ref = []
    ao_names_ref = []
    for i in [reference_id] + [j for j in range(len(models)) if j != reference_id]:
        if usable(i):
            data_for_discretization = models[i]
            MO_coeff_ref = data.MO_coeff[i]
            basis_sets_ref = models[i].comp_details.general.basis_set
            ao_names_ref = models[i].comp_details.general.ao_names
            if i != reference_id:
                messages.note(f"the reference log has no MO coefficients or basis set; the grids use "
                      f"{models[i].metadata.log_file} (same charge, multiplicity, geometry, orientation, solvent and SCF energy).")
            else:
                messages.debug("A reference data has been selected for the discretization process:", models[i].metadata.log_file)
            break
    if data_for_discretization is None:
        # Keywords of the program of the reference (Codex review of 5ac4272..b190566, finding F3d, 22/12/2026: the
        # Gaussian ones were given for ORCA too)
        advice = ("add pop=full and gfprint to the reference calculation" if package_ref == "gaussian"
                  else "add Print[ P_Basis ] 2 and Print[ P_MOs ] 1 to the reference calculation" if package_ref == "orca"
                  else "print the orbitals in the reference calculation")
        messages.warning("no log file with MO coefficients and basis set matches the reference "
              "(same charge, multiplicity, solvent and cartesian coordinates, orientation included; "
              f"{advice}): no MO, MEP or Fukui pictures (the pictures of a TD use its own orbitals).")

    return ReferenceData(
        package_ref=package_ref,
        charge_ref=charge_ref,
        multiplicity_ref=multiplicity_ref,
        MO_coeff_ref=MO_coeff_ref,
        basis_sets_ref=basis_sets_ref,
        ao_names_ref=ao_names_ref,
        data_for_discretization=data_for_discretization,
    )


def check_basis_and_MO_coefficients(reference_data: ReferenceData):
    """Whether the basis set of the reference data can be put on a grid.

    The basis set is classified as Cartesian, spherical or mixed (Gaussian 6-31G(2df):
    Cartesian d and spherical f) from the atomic orbital names. QMCkl handles the three cases
    (mixed basis sets were refused with orbkit, the grid engine until 19/11/2026).

    Parameters
    ----------
    reference_data : ReferenceData

    Returns
    -------
    discret_proc : bool
        True when the grid computations of the reference (MO, MEP, Fukui) can be done; a TD uses its own orbitals
        (data_enrichment.excited_states._td_orbitals).
    mo_viz_done : bool
        Always False here (flag of the MO pictures, set later).
    """
    discret_proc = False
    cartesian = False
    spherical = False
    # Define booelan to not repeat MO discretization process
    mo_viz_done = False

    # Test on Basis set and MO coefficients to ensure that the discretization process is doable
    # Than tests if basis set is cartesian or spherical or mixed
    if (len(set(reference_data.basis_sets_ref))) == 0 or (len(reference_data.MO_coeff_ref)) == 0 :
        messages.warning("no log file of the reference has its basis set and MO coefficients (pop=full gfprint "
                         "with Gaussian; Print[ P_Basis ] 2 and Print[ P_MOs ] 1 with ORCA): no MO pictures (those "
                         "of a TD use its own orbitals).")
        discret_proc = False
    elif (len(set(reference_data.basis_sets_ref))) != 0 and (len(reference_data.MO_coeff_ref)) != 0:
        messages.debug("MO coefficients and basis sets detected. MO pictures can be generated." )
        # Basis set names for D and F orbitals
        ao = []
        for i, orbitals in enumerate(reference_data.ao_names_ref) :
            ao.append(reference_data.ao_names_ref[i].split('_')[-1])
        ao_DF = []
        for i, orbitals in enumerate(ao) :
            # Isolate D and F atomic orbitals names
            # If cartesian, D may not appear in the name. We keep  the X coordinates for test
            if ("D" in ao[i]) or ("XX" in ao[i]) or ("F" in ao[i]) or ("XY" in ao[i]):
                ao_DF.append(ao[i])    
        for i, orbitals in enumerate(ao_DF) :        
            if ("XX" in ao_DF[i]):
                cartesian = True
            elif ("+" in ao_DF[i]) or reference_data.package_ref == 'orca':
                spherical = True

        # Test if there is no D or F functions
        if (len(ao_DF)) == 0 :
            for i, orbitals in enumerate(ao) :
            # Enumerate again to test if spherical or cartesian based on the p orbitals
                if ("PX" in ao[i]) :
                    cartesian = True
            # See which test could isolate a spherical p orbital
            #    else :
            #        spherical = True
            # Only s functions (e.g. He, H2 with 6-31G or STO-3G): cartesian and spherical
            # functions are then the same
            if not cartesian and all(name.rstrip().endswith("S") for name in ao):
                cartesian = True
                messages.debug("Basis set with s functions only")
        if (cartesian is True) and (spherical is True) :
            # Mixed basis sets (Gaussian 6-31G(2df): Cartesian d, spherical f; 5D 10F) are
            # handled shell by shell by qmckl_backend.
            discret_proc = True
            messages.debug("Mixed Cartesian/spherical basis set detected")
        elif (cartesian is True) and (spherical is False) :
            discret_proc = True
            messages.debug("Cartesian basis set detected")
        elif (cartesian is False) and (spherical is True) :
            discret_proc = True
            messages.debug("Spherical basis set detected")
        else :
            model = reference_data.data_for_discretization
            where = f" of {model.metadata.log_file}" if model is not None else ""
            raise ConformityError(
                f"The basis set{where} could not be recognized as Cartesian, spherical or mixed (names "
                "of the atomic orbitals), so that the orbitals cannot be put on a grid. " + REPORT_THE_BUG)
        if discret_proc is True :
            messages.info("All discretization tests OK.")

    return discret_proc, mo_viz_done


### CONFORMITY/UNIFORMITY TESTS
# Conformity and Uniformity between log files depend on chosen JSON keys
# All log files must correpond to the same formula and theory (functional and basis set)
# Same formulas, same theory and same NRE (nuclear repulsion energy) == same conformer
# If same conformer but different charges = Fukui process
# If same conformer but different NRE and job type = OPT_ES or FREQ_ES, related excited state
def tests(list_data_models: List[LogData], config: Config):
    """Run all the conformity tests and choose the reference.

    Parameters
    ----------
    list_data_models : list of LogData
        Parsed models (scanlog.process_logfile_list).
    config : Config

    Returns
    -------
    ValidatedData
        Job types, charges, reference model index and the model used for the grids.
    """
    extracted: ExtractedData = extract_data_models(list_data_models)

    run_selected_tests(extracted, config)
    check_emitting_states(list_data_models, config)
    
    # Test references (YAML index, then index among the parsed models)
    reference_id = reference_model_index(extracted, select_reference_log(extracted, config))
    check_automatic_reference(extracted, config, reference_id)
    
    # End of uniformity / conformity tests. 
    # At this point : we have a set of log files of a unique conformer
    # Or related excited state or related Single point
    messages.info("All conformity tests OK.")

    # PARENTING AND INFORMATION TESTS
    ### DISCRETIZATION TESTS
    messages.info("\nStarting discretization tests.")
    reference_data: ReferenceData = select_reference_data(extracted, reference_id) # TODO : pass reference_id
    discret_proc, mo_viz_done = check_basis_and_MO_coefficients(reference_data)
    
    validatedData = ValidatedData(
        job_types=extracted.job_types,
        nres_noES=extracted.nres_noES,
        charges=extracted.charges,
        charge_ref=reference_data.charge_ref,
        discret_proc=discret_proc,
        mo_viz_done=mo_viz_done,
        data_for_discretization=reference_data.data_for_discretization,
        ref_log_file_idx=reference_id
    )
    return validatedData



