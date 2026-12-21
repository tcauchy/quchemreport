"""Reading of the log files of quantum chemistry programs into LogData models.

A log file may contain several calculations (Gaussian Link1 jobs, ORCA compound jobs): it is
first split into steps, written to a temporary folder, and each completed step is read on its
own. A step is read with cclib (all the results) and RDKit (bonds and formula, see
utility_services.molecule_graph), then copied, section by section, into a LogData model
(utility_services.log_data). Values that cclib does not give for a log are left to None.

Gaussian and ORCA are supported; GAMESS and NWChem are accepted without splitting and untested.
A few values are read directly in the log, because cclib does not give them: the sum of
electronic and thermal energies, and the functional of ORCA calculations.
"""

import logging
import os
import re
import json
import pickle
import hashlib
import cclib
import numpy as np

from quchemreport.config.config import Config
from quchemreport.utility_services.log_data import EXCITED_GEOMETRY_TYPES, GAS_PHASE, LogData, level_of_theory, program_version_label
from quchemreport.utility_services import atom_order, molecule_graph, units
from quchemreport.parser_engine.orca_soc import read_orca_soc
from quchemreport.utility_services.errors import QuchemreportError
from quchemreport.utility_services import messages

scanlog_version = "1.0.2"

class ScanlogException(QuchemreportError):
    """Error while reading a log file (message for the user)."""


def split_logfile_gaussian(logfile, log_storage_path):
    """Split a Gaussian log file into its completed steps (one per "Normal termination").

    Each step is written as ``<name>_step_<k>.log`` in log_storage_path, with the Gaussian
    copyright line that cclib needs to recognize the program. A last step without normal
    termination (interrupted job) is ignored with a warning.

    Parameters
    ----------
    logfile : str
    log_storage_path : str
        Folder of the step files.

    Returns
    -------
    list of str
        Paths of the step files (empty when no step terminated normally).
    """
    log_files = []
    
    TERM = "Normal termination"
    
    with open(logfile, 'r') as log_fd:
        lines = log_fd.readlines()
    nbl = len(lines)
    
    file_cnt = 0
    base_fname = os.path.basename(logfile).rsplit('.', 1)[0]
    log_pat = os.path.join(log_storage_path, "%s_step_%s.log" % (base_fname, "%d"))
    cur_log = log_pat % file_cnt
    
    messages.debug(">>> Processing", cur_log, "...")
        
    # FLAG to add copyright at the beginning of each step.
    cur_log_fd = open(cur_log, "w")
    file_start = True
    trailing_job = False  # a new job started after the last normal termination
    for cur_l, line in enumerate(lines):
        if file_start:
            cur_log_fd.write(" Copyright (c) 1988,1990,1992,1993,1995,1998,2003,2009,2013,\n")
            cur_log_fd.write("            Gaussian, Inc.  All Rights Reserved.\n")
            file_start = False
            trailing_job = False
            
        cur_log_fd.write(line)
        # Start of a job (" Initial command:", " Entering Link 1"), or of the next step of a
        # Link1 job (" Link1:  Proceeding to internal job step number 2."): until 07/12/2026 only
        # the first two were looked for, so an interrupted second step of a Link1 job (OPT then
        # FREQ in one input) was ignored WITHOUT the warning below (audit point E4,
        # tests/test_interrupted_jobs.py). Line checked in Gaussian 09 D.01 logs; Gaussian 16:
        # to be confirmed (no Gaussian 16 here).
        if (" Initial command:" in line or " Entering Link 1" in line
                or " Link1:  Proceeding to internal job step" in line):
            trailing_job = True
        if line.find(TERM) > -1 :
            file_start = True
            trailing_job = False
            messages.debug("=> ",line)
            log_files.append(cur_log)
            cur_log_fd.close()
            file_cnt += 1
            if nbl > (cur_l + 1) :
                cur_log = log_pat % file_cnt
                messages.debug(">>> Processing", cur_log, "...")
                cur_log_fd = open(cur_log, "w")
                
    if not cur_log_fd.closed :
        cur_log_fd.close()
    if trailing_job and log_files:
        messages.warning(f"the last step of '{logfile}' has no '{TERM}' (interrupted job?); it is ignored.")
        
    return log_files


def split_logfile_gamess(logfile, log_storage_path):
    """One step per "TERMINATED NORMALLY" of a GAMESS log, without splitting (untested)."""
    log_files = []
    
    TERM = "TERMINATED NORMALLY"
    
    with open(logfile, 'r') as log_fd:
        lines = log_fd.readlines()
        
    for line in lines:
        if line.find(TERM) > -1 :
            messages.debug("=> ",line)
            log_files.append(logfile)
            
    return log_files


def split_logfile_orca(logfile, log_storage_path):
    """Split an ORCA log file into its completed steps (one per "Timings for individual
    modules").

    Each step is written as ``<name>_step_<k>.log`` with the ORCA header and the program
    version, so that cclib recognizes it. A last step without termination is ignored with a
    warning.

    Parameters
    ----------
    logfile : str
    log_storage_path : str

    Returns
    -------
    list of str
    """
    log_files = []
    
    TERM = "Timings for individual modules:"
    program_version = ""
    
    with open(logfile, 'r') as log_fd:
        lines = log_fd.readlines()
    nbl = len(lines)

    file_cnt = 0
    base_fname = os.path.basename(logfile).rsplit('.', 1)[0]
    log_pat = os.path.join(log_storage_path, "%s_step_%s.log" % (base_fname, "%d"))
    cur_log = log_pat % file_cnt
    
    messages.debug(">>> Processing", cur_log, "...")
        
    # FLAG to add software name and version at the beginning of each step.
    cur_log_fd = open(cur_log, "w")
    file_start = True
    trailing_job = False  # a new job started after the last normal termination
    for cur_l, line in enumerate(lines):
        if file_start:
            cur_log_fd.write("\nO   R   C   A\n")
            if program_version != "" :
                cur_log_fd.write("\n"+program_version+"\n")
            file_start = False
            trailing_job = False
        if "CARTESIAN COORDINATES (ANGSTROEM)" in line:
            trailing_job = True

        if "Program Version" in line:
            program_version = line

        cur_log_fd.write(line)
        if line.find(TERM) > -1 :
            file_start = True
            trailing_job = False
            messages.debug("=> ",line)
            log_files.append(cur_log)
            cur_log_fd.close()
            file_cnt += 1
            if nbl > (cur_l + 1) :
                cur_log = log_pat % file_cnt
                messages.debug(">>> Processing", cur_log, "...")
                cur_log_fd = open(cur_log, "w")
                
    if not cur_log_fd.closed :
        cur_log_fd.close()
    if trailing_job and log_files:
        messages.warning(f"the last step of '{logfile}' has no '{TERM}' (interrupted job?); it is ignored.")
        
    return log_files


def split_logfile(logfile, program, log_storage_path=""):
    """Split a log file into its completed steps, according to the program.

    Parameters
    ----------
    logfile : str
    program : str
        Program: gaussian, orca (gamess, nwchem: untested).
    log_storage_path : str, optional

    Returns
    -------
    list of str
        Paths of the step files.

    Raises
    ------
    ScanlogException
        Unsupported program, or the file could not be split.
    """
    try:
        messages.debug(">>> PROGRAM:", program)

        def unsupported_program(*args, **kwargs):
            raise ScanlogException(f"Unsupported program: {program}.")

        dispatch = {
            "gaussian": split_logfile_gaussian,
            ### TODO: GAMESS not tested, accepted here only for Riken
            ### DB insertion purpose (only OPT mono step)
            "gamess": split_logfile_gamess,
            ### TODO: NWChem not tested
            ### we assume normal termination already tested
            "nwchem": lambda *_: [logfile],
            "orca": split_logfile_orca,
        }

        handler = dispatch.get(program, unsupported_program)
        log_files = handler(logfile, log_storage_path)

        messages.debug(">>> Steps :", log_files, "\n")

        return log_files

    except ScanlogException as err:
        raise err
    except Exception as err:
        # traceback: cli.py prints it with logging.level debug (and to quchemreport.log), chained
        # to this ScanlogException ("from err"); it was printed here too until 06/12/2026
        raise ScanlogException(f"'{logfile}' could not be split into its calculation steps "
                               f"({type(err).__name__}: {err}). Check that it is a complete output of "
                               f"{program} (program in the YAML file).") from err


def nuclear_repulsion_energy(data, slice_id=-1):
    """Nuclear repulsion energy of a geometry of a cclib result, in hartree.

    The coordinates are rounded to 1e-5 Angstrom, so that the same geometry written by two
    calculations gives the same value: it identifies the conformer in the conformity tests
    (conformity.same_nre).

    Parameters
    ----------
    data : cclib ccData
    slice_id : int, optional
        Geometry of the calculation (last one by default; 0 for the starting geometry).

    Returns
    -------
    float
    """
    nre = 0.0
    for i in range(data.natom):
        ri = np.array([float("%.5f" % k) for k in data.atomcoords[slice_id][i]])
        zi = data.atomnos[i]
        for j in range(i + 1, data.natom):
            rj = np.array([float("%.5f" % k) for k in data.atomcoords[slice_id][j]])
            zj = data.atomnos[j]
            d = np.linalg.norm(ri - rj)
            nre += zi * zj / d
    return float("%.5f" % (nre * units.ANGSTROM_PER_BOHR))


def try_update_value(
    data_model: LogData,
    attr_path: str,
    obj_or_dict,
    dict_path: list = None,
    nullable: bool = True
):
    """Copy a value, or a value of a nested dict, into an attribute of a LogData model.

    Parameters
    ----------
    data_model : LogData
    attr_path : str
        Dotted path of the attribute, e.g. ``"comp_details.general.functional"``.
    obj_or_dict : object or dict
        The value, or the dict (cclib JSON, cclib metadata) that contains it.
    dict_path : list of str, optional
        Keys of the value in obj_or_dict; the value is obj_or_dict itself when omitted.
    nullable : bool, optional
        When True (default), a missing key or a value refused by the model leaves the
        attribute unchanged; when False, it raises.

    Raises
    ------
    AttributeError
        attr_path is not an attribute of the model (programming error).
    ScanlogException, ValueError
        Missing or invalid value with nullable False.
    """
    try:
        # Extract value from nested dict if dict_path is provided
        value = obj_or_dict
        if dict_path:
            for key in dict_path:
                value = value[key]

        # Traverse the attr_path in data_model to get the final target
        parts = attr_path.split(".")
        target = data_model
        for attr in parts[:-1]:
            if not hasattr(target, attr):
                raise AttributeError(attr)
            target = getattr(target, attr)

        final_attr = parts[-1]
        if not hasattr(target, final_attr):
            raise AttributeError(final_attr)

        setattr(target, final_attr, value)

    except KeyError as e:
        if nullable:
            return
        raise ScanlogException(f"Missing key {e} in provided data and nullable=False for path {dict_path}")

    except AttributeError as e:
        raise AttributeError(f"Fatal: Invalid attribute path '{e}' in 'MODEL_OBJECT.{attr_path}'")

    # A value refused by the model (pydantic: ValidationError, a ValueError), a None or a list
    # where a dict is expected (TypeError), a list too short (IndexError). Until 06/12/2026
    # "except Exception": a bug of the program was then a missing value (review step 11).
    except (ValueError, TypeError, IndexError) as e:
        if not nullable:
            raise ValueError(f"Fatal: Failed to assign value to 'MODEL_OBJECT.{attr_path}': {e}")



# Gaussian names of the integration grids (option Int=...), by the names of cclib
GAUSSIAN_GRIDS = {"sg1": "SG1Grid", "coarse": "CoarseGrid", "fine": "FineGrid", "ultrafine": "UltraFine",
                  "superfine": "SuperFineGrid"}


# Semiempirical methods that cclib gives as DFT functionals (Gaussian, E(RPM6)...): they have no integration grid
SEMIEMPIRICAL_METHODS = {"AM1", "CNDO", "INDO", "MNDO", "PDDG", "PM3", "PM3MM", "PM6", "PM7", "ZINDO/S"}


GRID_NOT_PRINTED = "default (not printed in the log)"


def default_grid_label(version):
    """"Gaussian 09 default (not printed in the log)", from cclib's package_version ("2009+D.01")."""
    return f"{program_version_label('gaussian', version).split(',')[0]} {GRID_NOT_PRINTED}"


def integration_grid_label(metadata):
    """DFT integration grid of a log as the report writes it, from cclib's metadata["dft_grid"]: the name of the
    Gaussian grid, "99 radial shells, 590 angular points", or the grids as ORCA prints them; None without DFT.

    Gaussian 09 does not print its default grid: "Gaussian 09 default (not printed in the log)" (Thomas Cauchy,
    17/12/2026). The name is not inferred: FineGrid in general, SG1Grid for some jobs (Gaussian 09 manual, keyword
    Integral). A grid asked in the input sets IOp 3/75 in the route (checked on about 200 logs, 17/12/2026), so that the
    default is written only when the route is read and has no such option: an older cclib, which reads no grid,
    gives no row instead of a wrong one.

    Parameters
    ----------
    metadata : dict
        cclib metadata of the log.
    """
    grid = metadata.get("dft_grid")
    if grid is not None:
        if isinstance(grid, (tuple, list)):
            return f"{grid[0]} radial shells, {grid[1]} angular points"
        return GAUSSIAN_GRIDS.get(grid, str(grid))
    routes = metadata.get("routes")
    if (metadata.get("package") != "Gaussian" or not routes or "DFT" not in metadata.get("methods", [])
            or metadata.get("functional") in SEMIEMPIRICAL_METHODS
            or any(75 in route.get(3, {}) for route in routes)):
        return None
    return default_grid_label(metadata.get("package_version"))


def general_param_subsection(data_model: LogData, data_json, data):
    """Fill ``comp_details.general``: program and version, methods, functional and dispersion,
    basis set (pickled with its MD5 hash, to compare basis sets), atomic orbitals, closed or
    open shell, solvent, SCF targets and core electrons.
    """
    all_unique_theory = np.array([])
    try:
        all_unique_theory = np.unique(data.metadata['methods'])
        if len(all_unique_theory) > 1:
            theo_array = np.array(data.metadata['methods'])
            _, theo_indices = np.unique(theo_array, return_index=True)
            theo_indices.sort()
            theo_array = theo_array[theo_indices]
        else:
            theo_array = all_unique_theory
    # no list of methods in the cclib metadata (KeyError), or methods that cannot be sorted
    # together (TypeError). Bare except until 06/12/2026 (review step 11).
    except (KeyError, AttributeError, TypeError):
        theo_array = 'N/A'
        
    if theo_array.__class__ != str :
        if len(theo_array) > 0:
            theo_array = theo_array.tolist() if (theo_array != 'N/A').any() else 'N/A'
        else:
            theo_array = 'N/A'
            
    if len(all_unique_theory) > 0:
        all_unique_theory = all_unique_theory.tolist() if (all_unique_theory != 'N/A').any() else 'N/A'
    else:
        all_unique_theory = 'N/A'
        
    methods = data.metadata.get('methods', ['N/A'])

    try_update_value(data_model, "comp_details.general.package", data.metadata, ['package'])
    if data_model.comp_details.general.package != None:
        data_model.comp_details.general.package = data_model.comp_details.general.package.lower()
    try_update_value(data_model, "comp_details.general.package_version", data.metadata, ['package_version'])
    try_update_value(data_model, "comp_details.general.all_unique_theory", all_unique_theory)
    
    if len(methods) > 0:
        try_update_value(data_model, "comp_details.general.last_theory", methods[-1])
        
    try_update_value(data_model, "comp_details.general.list_theory", theo_array)
    try_update_value(data_model, "comp_details.general.functional", data.metadata, ['functional'])
    try_update_value(data_model, "comp_details.general.dispersion", data.metadata, ['dispersion'])
    # A dispersion energy without a model that cclib names (06/12/2026, audit point A1: Gaussian
    # "Petersson-Frisch Dispersion energy=" of APFD with cclib 8cdeef63) is still a correction:
    # "unidentified" keeps it in the level of theory, so that it is not compared as no dispersion.
    if data_model.comp_details.general.dispersion is None and getattr(data, "dispersionenergies", None) is not None:
        data_model.comp_details.general.dispersion = "unidentified"
    try_update_value(data_model, "comp_details.general.basis_set_name", data.metadata, ['basis_set'])
    
    # basis set Pickle version
    # gbasis is absent when the log does not print the basis set (Gaussian without gfprint).
    # Bare except around the whole block until 06/12/2026 (review step 11).
    gbasis = getattr(data, "gbasis", None)
    if gbasis is not None:
        basis_str = pickle.dumps(gbasis, protocol=0)
        basis_hash = hashlib.md5(basis_str).hexdigest()
        try_update_value(data_model, "comp_details.general.basis_set", basis_str.decode()) # "%s"  % basis_str[2:-1])
        try_update_value(data_model, "comp_details.general.basis_set_md5", basis_hash)
    
    try_update_value(data_model, "comp_details.general.basis_set_size", data_json, ['properties', 'orbitals', 'basis number'])
    try_update_value(data_model, "comp_details.general.ao_names", data_json, ['atoms', 'orbitals', 'names'])
    
    try:
        # A ROHF/ROKS open shell (multiplicity > 1) also has a single set of MO energies
        data_model.comp_details.general.is_closed_shell = repr(data.mult == 1
                                                            and (len(data.moenergies) == 1
                                                                 or np.allclose(*data.moenergies, atol=1e-6)))
    # no multiplicity or MO energies in the log (AttributeError); alpha and beta MO energies of
    # different lengths (ValueError). Bare except until 06/12/2026 (review step 11).
    except (AttributeError, ValueError, TypeError):
        pass
    
    # Until 17/12/2026 the grid was read from a key that cclib never wrote, and the row of the report never appeared
    data_model.comp_details.general.integration_grid = integration_grid_label(data.metadata)
    data_model.comp_details.general.ri = data.metadata.get("ri") or None
    data_model.comp_details.general.auxiliary_basis_sets = data.metadata.get("aux_basis") or None
    # Implicit solvent, as cclib reads it (metadata solvent_model, solvent_name, solvent_params).
    # Until 27/11/2026 the keys 'solvent' and 'scrf' were read, which cclib does not write: the
    # solvent never reached the report.
    data_model.comp_details.general.solvent, data_model.comp_details.general.solvent_reaction_field = \
        solvent_description(data.metadata)
    data_model.comp_details.general.scf_solvation = data.metadata.get("scf_solvation")
    try_update_value(data_model, "comp_details.general.scf_targets", data_json, ['optimization', 'scf', 'targets'])
    try_update_value(data_model, "comp_details.general.core_electrons_per_atoms", data_json, ['atoms', 'core electrons'])


def split_deexcitations(excited_states):
    """Moves the de-excitation amplitudes (Y) of et_transitions to et_deexcitations.

    cclib stores the de-excitations, when the log prints them (Gaussian with IOp(9/40), Q-Chem),
    in etsecs with the orbitals reversed: from the virtual to the occupied orbital. They are
    kept apart here, as (occupied, virtual, Y), so that et_transitions holds the excitations X
    only, as all its users expect (density differences, NTO, table of the main excitations),
    and the transition density can use X + Y (data_enrichment.transition_densities.ES_densities). An entry is
    a de-excitation when it goes from a higher to a lower orbital of the same spin (the occupied
    orbitals of the ground state come first)."""
    transitions = excited_states.et_transitions
    if not transitions:
        return
    kept, deexcitations = [], []
    for state in transitions:
        x, y = [], []
        for start, end, c in state:
            if start[1] == end[1] and start[0] > end[0]:
                y.append((tuple(end), tuple(start), c))
            else:
                x.append((tuple(start), tuple(end), c))
        kept.append(x)
        deexcitations.append(y)
    excited_states.et_transitions = kept
    excited_states.et_deexcitations = deexcitations


# Solvation requests in the input echo that cclib stores (metadata "keywords": the route sections of
# Gaussian, the "!" keywords of ORCA; "input_file_contents" for the ORCA blocks). Gaussian: any SCRF
# keyword (bare SCRF is PCM in water) except SCRF=Check, which Gaussian writes itself in the route of
# a chained step (Opt then Freq) even in the gas phase (hcn_ts, NH3_plan, h2co OPT_FREQ_ES1 in tests/data).
GAUSSIAN_SCRF = re.compile(r"\bscrf\b\s*=?\s*(\([^)]*\)|[^\s(]+)?", re.IGNORECASE)
ORCA_SOLVATION_KEYWORDS = ("cpcm", "smd", "cosmo", "ddcosmo", "alpb")   # cpcmc, cosmors start with these
ORCA_SOLVATION_BLOCK = re.compile(r"^\s*%\s*(cpcm|cosmors)\b", re.IGNORECASE | re.MULTILINE)


def solvation_request(metadata):
    """The solvation keyword of the input, as echoed in the log and stored by cclib, or None.

    Parameters
    ----------
    metadata : dict
        cclib metadata (package, keywords, input_file_contents).

    Returns
    -------
    str or None
        e.g. ``"scrf=(dipole,solvent=water,read)"`` (Gaussian), ``"COSMORS(water)"`` or ``"%cpcm
        block"`` (ORCA); None when the input asks for no solvent (or SCRF=Check only).
    """
    keywords = metadata.get("keywords") or []
    if metadata.get("package") == "Gaussian":
        for route in keywords:
            for match in GAUSSIAN_SCRF.finditer(route):
                options = (match.group(1) or "").strip("()").lower().replace(" ", "").split(",")
                if "check" not in options:
                    return match.group(0).strip()
        return None
    if metadata.get("package") == "ORCA":
        for keyword in keywords:
            if keyword.lower().startswith(ORCA_SOLVATION_KEYWORDS):
                return keyword
        block = ORCA_SOLVATION_BLOCK.search(metadata.get("input_file_contents") or "")
        if block:
            return f"%{block.group(1).lower()} block"
    return None


# Printing cutoff of the excitation amplitudes (see amplitude_print_cutoff). Gaussian: IOp(9/40=N) in
# the route (one IOp(...) may set several overlays: IOp(9/40=4,9/41=5)); ORCA: tprint in the %tddft
# block (%cis is the older name of the same block), on one or several lines.
GAUSSIAN_IOP = re.compile(r"\biop\s*\(([^)]*)\)", re.IGNORECASE)
GAUSSIAN_IOP_9_40 = re.compile(r"\b9/40\s*=\s*(\d+)")
ORCA_TDDFT_BLOCK = re.compile(r"%\s*(?:tddft|cis)\b(.*?)\bend\b", re.IGNORECASE | re.DOTALL)
ORCA_TPRINT = re.compile(r"\btprint\s+([-+0-9.eEdD]+)", re.IGNORECASE)
# Default cutoffs, absent any keyword: Gaussian prints |c| > 0.1, ORCA the weights c^2 > 0.01.
# Gaussian manual, Overlay 9 (gaussian.com/?p=3309, G16 Rev. C.01, read 08/12/2026): IOp(9/40)
# "L913, L914: Threshold for printing eigenvector components", 0 -> ITHR = 1, N -> ITHR = N,
# threshold 10^-ITHR. ORCA 6.1 manual, TD-DFT section: "TPrint 0.0001 # cut-off for the wave function
# printing, default= 0.01"; its prose says "coefficients smaller than 0.01 are omitted" but its SF-CIS
# example prints "the weight ... if larger than 1.0e-02" (weight = c^2): the logs decide for the weight.
# Logs of studies/2026-12-08-amplitude-completeness (Gaussian 09 D.01, ORCA 6.1): smallest printed
# amplitude 0.1001 for Gaussian, |c| 0.101 (c^2 0.0102) for ORCA by default, never |c| 0.01-0.1;
# with IOp(9/40=4) down to 0.0001, with tprint 1e-6 down to |c| 0.0010 (c^2 1e-6).
GAUSSIAN_DEFAULT_PRINT_CUTOFF = 0.1
ORCA_DEFAULT_TPRINT = 0.01


def amplitude_print_cutoff(metadata):
    """Cutoff below which the program does not print the excitation amplitudes, read from the input
    echo that cclib stores, or None for another program.

    Why (Thomas Cauchy, 08/12/2026, docs/decisions/2026-12-08-amplitude-threshold.md): the pictures
    of the excited states (density differences, transition densities, NTO) use the printed
    amplitudes only; how complete they are depends on this cutoff, which the computational details
    give for every log with amplitudes.

    Parameters
    ----------
    metadata : dict
        cclib metadata (package, keywords, input_file_contents).

    Returns
    -------
    dict or None
        ``{"quantity": "abs", "value": 0.1, "source": None}`` (Gaussian: |c| as printed in the log;
        source the keyword that sets it, None for the default), ``{"quantity": "weight",
        "value": 1e-06, "source": "tprint 1e-6"}`` (ORCA: the weight c^2).
    """
    package = metadata.get("package")
    if package == "Gaussian":
        for route in metadata.get("keywords") or []:
            for iop in GAUSSIAN_IOP.finditer(route):
                match = GAUSSIAN_IOP_9_40.search(iop.group(1))
                # N = 0 is the default of every Gaussian IOp
                if match and int(match.group(1)) > 0:
                    n = int(match.group(1))
                    return {"quantity": "abs", "value": 10.0 ** -n, "source": f"IOp(9/40={n})"}
        return {"quantity": "abs", "value": GAUSSIAN_DEFAULT_PRINT_CUTOFF, "source": None}
    if package == "ORCA":
        for block in ORCA_TDDFT_BLOCK.finditer(metadata.get("input_file_contents") or ""):
            match = ORCA_TPRINT.search(block.group(1))
            if match:
                text = match.group(1)
                try:
                    value = float(text.lower().replace("d", "e"))
                except ValueError:
                    continue
                return {"quantity": "weight", "value": value, "source": f"tprint {text}"}
        return {"quantity": "weight", "value": ORCA_DEFAULT_TPRINT, "source": None}
    return None


def solvent_description(metadata):
    """(description, model) of the implicit solvent read by cclib.

    ("water (SMD-IEFPCM, dielectric constant 78.36)", "SMD-IEFPCM") when cclib reads the model;
    ("none (gas phase)", None) when the input asks for no solvent; ("unknown (the input asks for
    scrf=(dipole,...), model not read)", "unknown") when the input asks for a solvent that cclib does
    not read.

    Why (06/12/2026, audit point A1, the maintainer's decision: unknown is shown, with a warning in
    conformity.check_solvent, and does not stop by itself): before, a model that cclib does not read
    was reported as gas phase. Measured with water single points (validation point_A1, job 61846):
    the Onsager model of Gaussian (scrf=dipole) changes the energy by 4.3 kcal/mol and was shown as
    gas phase, as was openCOSMO-RS of ORCA 6.1; ORCA 6.1 also accepts DDCOSMO(water) and ignores it
    (same energy as in the gas phase), shown as unknown here: the log does not tell which is true.
    The request is read from the input echo that cclib stores, so that no log is read directly.
    """
    model = metadata.get("solvent_model")
    if not model:
        request = solvation_request(metadata)
        if request is not None:
            return f"unknown (the input asks for {request}, model not read)", "unknown"
        return GAS_PHASE, None
    name = metadata.get("solvent_name")
    epsilon = (metadata.get("solvent_params") or {}).get("epsilon")
    details = model + (f", dielectric constant {epsilon:.2f}" if epsilon is not None else "")
    return f"{name or 'unnamed solvent'} ({details})", model


def geometry_param_subsection(data_model: LogData, data_json, data):
    """Fill ``comp_details.geometry`` (convergence targets of the optimization)."""
    try_update_value(data_model,"comp_details.geometry.geometric_targets", data_json, ['optimization', 'geometric targets'])


def freq_param_subsection(data_model: LogData, data_json, data):
    """Fill ``comp_details.freq`` (temperature, anharmonicity, and the conventions of the thermochemistry:
    pressure, rotational symmetry number and its point group, model of the vibrational entropy)."""
    try_update_value(data_model, "comp_details.freq.temperature", data_json, ['properties', 'temperature'])
    try_update_value(data_model, "comp_details.freq.anharmonicity", data_json, ['vibrations', 'anharmonicity constants'])
    # Frequency scale factors applied by the program (F-SCI-5, 19/12/2026): for the thermochemistry, and already in
    # the printed frequencies. Read for every log with frequencies, before the test on the temperature: ORCA prints
    # its factor with the frequencies. Measured on the 37 Gaussian and ORCA frequency outputs of tests/data and of
    # cclib: every one gives both factors (1.0 but in the two logs made with 0.97).
    data_model.comp_details.freq.thermochemistry_frequency_scale_factor = \
        data.metadata.get("thermochemistry_frequency_scale_factor")
    data_model.comp_details.freq.vibfreqs_scale_factor = data.metadata.get("vibfreqs_scale_factor")
    # Conventions of the thermochemistry (audit finding F-SCI-5, 18/12/2026): the report states them under
    # the table, since G and S depend on them. Only for a log with a thermochemistry (temperature read):
    # Gaussian prints its full point group in every log.
    if getattr(data, "temperature", None) is None:
        return
    metadata = data.metadata
    pressure = getattr(data, "pressure", None)
    data_model.comp_details.freq.pressure = float(pressure) if pressure is not None else None
    data_model.comp_details.freq.rotational_symmetry_number = metadata.get("rotational_symmetry_number")
    # Gaussian takes the symmetry number from the full point group (symmetry_detected); ORCA detects a
    # point group for it at the start of its thermochemistry, even without symmetry in the SCF
    data_model.comp_details.freq.point_group = (metadata.get("thermochemistry_point_group")
                                                or metadata.get("symmetry_detected"))
    data_model.comp_details.freq.vibrational_entropy_model = metadata.get("vibrational_entropy_model")
    data_model.comp_details.freq.vibrational_entropy_reference_frequency = \
        metadata.get("vibrational_entropy_reference_frequency")


def td_param_subsection(data_model: LogData, data_json, data):
    """Fill ``comp_details.excited_states`` (number of excited states)."""
    # Number of states from the cclib attribute etenergies: the JSON entry used before
    # ('transitions' / 'electronic transitions') gave 3 instead of 20 states for an ORCA TD
    # with triplets and SOC, and 1 instead of 10 for an ORCA excited-state optimization.
    etenergies = getattr(data, "etenergies", None)
    if etenergies is not None and len(etenergies):
        data_model.comp_details.excited_states.nb_et_states = len(etenergies)
    # Printing cutoff of the amplitudes, for the logs that have some (checked against them in
    # data_enrichment.excited_states.checked_print_cutoff)
    if getattr(data, "etsecs", None):
        data_model.comp_details.excited_states.amplitude_print_cutoff = amplitude_print_cutoff(data.metadata)
    # TD-DFT / RPA / TDA / CIS: Gaussian from the DFT= and DoRPA= flags, ORCA from its "Tamm-Dancoff
    # approximation" line (cclib); the gauge of the CD and CPL spectra depends on it (audit finding F-SCI-3)
    if etenergies is not None and len(etenergies):
        try_update_value(data_model, "comp_details.excited_states.method", data.metadata, ['excited_states_method'])
        try_update_value(data_model, "comp_details.excited_states.solvation", data.metadata, ['excited_states_solvation'])
        if "state_specific_solvation" in data.metadata:
            data_model.comp_details.excited_states.state_specific = {
                **data.metadata["state_specific_solvation"], "state": data.metadata.get("opt_state")}
    ## TODO:
    # data_model.comp_details.excited_states.et_sym_constraints = 'N/A/'


def wavefunction_results_subsection(data_model: LogData, data_json, data):
    """Fill ``results.wavefunction``: orbitals, total energy, charges, moments, SCF values.

    The MO energies, symmetries and coefficients are kept up to the first virtual orbital
    above 10 eV, and at least 30 virtual orbitals above the HOMO, to keep the model small.
    Energies that Gaussian cannot print (``**********``, e.g. the 1s orbital of iodine in an
    all-electron basis set) are NaN in cclib: they become -inf, so that the energies stay
    usable. When the MO data are incomplete, a warning is printed and no grid can be made
    from this log.
    """
    try_update_value(data_model, "results.wavefunction.homo_indexes", data_json, ['properties', 'orbitals', 'homos'])
    try_update_value(data_model, "results.wavefunction.MO_energies", data_json, ['properties', 'orbitals', 'energies'])
    try_update_value(data_model, "results.wavefunction.MO_sym", data_json, ['properties', 'orbitals', 'molecular orbital symmetry'])
    # MO_number, MO_energies, MO_sym, MO_coefs

    try:
        try_update_value(data_model, "results.wavefunction.MO_number", data_json, ['properties', 'orbitals', 'MO number'], 
                            nullable=False) # not nullable in this context, exception catched.
        # Energies too low for the printed format (Gaussian "**********", e.g. 1s of iodine in an
        # all-electron basis set) are NaN in cclib and null in its JSON, which made the whole
        # MO_energies list invalid (None): they become -inf, in every spin.
        for moen in data.moenergies:
            moen[np.isnan(moen)] = -np.inf
        w_cut = np.where(data.moenergies[-1] > 10.)
        b_cut = min(max(w_cut[0][0] if len(w_cut[0]) > 0 else 0,
                        data.homos.max() + 31),
                    len(data.moenergies[-1]))
        try_update_value(data_model, "results.wavefunction.MO_number_kept", int(b_cut))

        # prune energies and sym
        try_update_value(data_model, "results.wavefunction.MO_energies", [[float(e) for e in moen[:b_cut]] for moen in data.moenergies])
        
        # Problem if there is no MO_sym like in ORCA !
        # TODO : Check if correct logique (if there is no MO_sys, while do we use a MO_Sym value to calculate it ?)
        if data_json.get('properties', {}).get('orbitals', {}).get('molecular orbital symmetry'):
            try_update_value(data_model, "results.wavefunction.MO_sym", [mosym[:b_cut] for mosym in data_json['properties']['orbitals']['molecular orbital symmetry']])
        # if "MO_sym" in section : 
        #     try_update_value(data_model, "results.wavefunction.MO_sym", [mosym[:b_cut] for mosym in section["MO_sym"]])
        
        # prune mocoeffs (Sparse version removed)
        mo_coefs = []
        # take last mocoeffs  (-2 with alpha/beta or -1)
        nb_coef = -2 if len(data.moenergies) == 2 else -1
        for a in data.mocoeffs[nb_coef:]:
            mo_coefs.append(a.tolist())
            
        # data insertion into JSON
        data_model.results.wavefunction.MO_coefs = mo_coefs
    except Exception as e:
        # partial MO data: no orbital pictures can be made from this log
        messages.warning(f"MO data of {getattr(data, 'quchemreport_logfile', '?')} could not be read "
              f"({type(e).__name__}: {e}); no orbital grids from this log.")
    
    # Total energy of the method (coupled cluster, MP2, double hybrid or SCF), in hartree; left
    # None when absent (see _total_energy)
    total, method = _total_energy(data_json, data)
    if total is not None:
        data_model.results.wavefunction.total_molecular_energy = total
        data_model.results.wavefunction.total_energy_method = method

    # <S^2> of the SCF determinant, one value per SCF: the last one is the final geometry (audit finding F-SCI-4).
    # cclib gives it since its branch scf-spin-expectation (16/12/2026, cclib issue #654); None with an older cclib
    spin_expectations = getattr(data, "spinexpect", None)
    if spin_expectations is not None and len(spin_expectations):
        data_model.results.wavefunction.scf_s2 = float(spin_expectations[-1])
    
    try_update_value(data_model, "results.wavefunction.Mulliken_partial_charges", data_json, ['properties', 'partial charges', 'mulliken'])
    
    try: 
        data_model.results.wavefunction.moments = data.moments 
    # Dipolar moments not present depending on the verbosity of log (AttributeError), or refused
    # by the model (ValueError). Bare except until 06/12/2026 (review step 11).
    except (AttributeError, ValueError):
        pass
    
    try:
        data_model.results.wavefunction.SCF_values = data_json['optimization']['scf']['values'][-1][-1] 
    # no SCF values in the log (KeyError, IndexError, TypeError), or a value refused by the model
    # (pydantic ValidationError, a ValueError): the last value is the energy change of the last
    # SCF cycle, None (NaN in cclib) when the SCF converged in one cycle, as in the Gaussian FREQ
    # and TD logs of tests/data that restart from the converged optimization (guess=read: Gaussian
    # prints RMSDP and MaxDP but no DE on the first cycle; h2co/FREQ.log, checked 06/12/2026).
    # The value is then left unset, as before. Bare except until 06/12/2026 (review step 11).
    except (KeyError, IndexError, TypeError, ValueError):
        pass
    
    try_update_value(data_model, "results.wavefunction.virial_ratio", data_json, ['optimization', 'scf', 'virialratio'])
    
    # TODO: # data_model.results.wavefunction.Hirshfeld_partial_charges  = 'N/A' # see scanlog
    try:
        data_model.results.wavefunction.Hirshfeld_partial_charges = data.atomcharges["hirshfeld"].tolist()
    # no charges (AttributeError) or no Hirshfeld charges (KeyError), as CM5 below, or values
    # refused by the model (ValueError). Bare except until 06/12/2026 (review step 11).
    except (AttributeError, KeyError, ValueError):
        pass
    # CM5 charges (Gaussian pop=hirshfeld prints them with the Hirshfeld ones; ORCA has none).
    # Not read before 27/11/2026, although the report has a CM5 column.
    try:
        data_model.results.wavefunction.CM5_partial_charges = data.atomcharges["cm5"].tolist()
    except (AttributeError, KeyError):
        pass


def geom_results_subsection(data_model: LogData, data_json, data):
    """Fill ``results.geometry``: nuclear repulsion energy, optimization status, coordinates
    (Angstrom) and geometric convergence values.
    """
    try_update_value(data_model, "results.geometry.nuclear_repulsion_energy_from_xyz", nuclear_repulsion_energy(data))
    try_update_value(data_model, "results.geometry.OPT_DONE", data_json, ['optimization', 'done'])
    try_update_value(data_model, "results.geometry.elements_3D_coords", data_json, ['atoms', 'coords', '3d'])
    try_update_value(data_model, "results.geometry.geometric_values", data_json, ['optimization', 'geometric values'])


def _electronic_thermal_energy(logfile):
    """Last sum of electronic and thermal energies of a Gaussian or ORCA log, in hartree.

    Read in the log because cclib does not give it.

    Parameters
    ----------
    logfile : str

    Returns
    -------
    float or None
        None when the log has no thermochemistry.
    """
    import re
    if not logfile or not os.path.isfile(logfile):
        return None
    patterns = (r"Sum of electronic and thermal Energies=\s*(-?\d+\.\d+)",    # Gaussian
                r"Total thermal energy\s+(-?\d+\.\d+)\s+Eh")                 # ORCA
    value = None
    with open(logfile, errors="replace") as fd:
        for line in fd:
            for pattern in patterns:
                found = re.search(pattern, line)
                if found:
                    value = float(found.group(1))
    return value


_ORCA_FUNCTIONAL_NAMES = {name.lower() for name in (
    "HFS", "LDA", "LSD", "VWN", "VWN3", "VWN5", "PWLDA", "BP86", "BP", "BLYP", "OLYP", "GLYP", "XLYP", "PW91",
    "mPWPW", "mPWLYP", "PBE", "RPBE", "revPBE", "PWP", "B97-D", "B97-D3", "B97-3c", "TPSS", "M06L", "M06-L",
    "SCAN", "rSCAN", "r2SCAN", "r2SCAN-3c", "B97M-V", "B97M-D3BJ", "B97M-D4", "B1LYP", "B3LYP", "B3LYP/G",
    "O3LYP", "X3LYP", "B1P", "B3P", "B3PW", "PW1PW", "mPW1PW", "mPW1LYP", "PBE0", "revPBE0", "PBEh-3c",
    "HSE06", "TPSSh", "TPSS0", "M06", "M062X", "M06-2X", "MN15", "MN15L", "PW6B95", "BHandHLYP", "r2SCANh",
    "r2SCAN0", "r2SCAN50", "wB97", "wB97X", "wB97X-D3", "wB97X-D3BJ", "wB97X-D4", "wB97X-V", "wB97M-V",
    "wB97M-D3BJ", "wB97M-D4", "wB97X-3c", "CAM-B3LYP", "LC-BLYP", "LC-PBE", "LC-wPBE", "B2PLYP", "B2GP-PLYP",
    "mPW2PLYP", "DSD-BLYP", "DSD-PBEP86", "DSD-PBEB95", "PWPB95", "wB2PLYP", "wB2GP-PLYP", "RSX-QIDH",
    "PBE-QIDH", "PBE0-DH", "B3LYP-D3", "PBE0-D3")}


def _orca_functional(logfile, keywords=None):
    """Functional of an ORCA calculation, read in the log (cclib does not give it for ORCA).

    The functional keyword of the input is followed by the definition printed by ORCA
    (exchange, correlation, HF exchange and DFT scalings, range separation, perturbative
    correction), so that two calculations with the same keyword but modified parameters
    are seen as different levels of theory.

    Parameters
    ----------
    logfile : str
    keywords : list of str, optional
        Keywords of the input line (cclib metadata["keywords"]).

    Returns
    -------
    str or None
        e.g. ``"B3LYP (Exchange B88, Correlation LYP, HF exchange 0.2, ...)"``; None
        when the log has no DFT block.
    """
    import re
    if not logfile or not os.path.isfile(logfile):
        return None
    fields = (("Exchange", r"^\s*Exchange Functional\s+Exchange\s+\.+\s*(\S+)"),
              ("Correlation", r"^\s*Correlation Functional\s+Correlation\s+\.+\s*(\S+)"),
              ("HF exchange", r"ScalHFX\s+\.+\s*(\S+)"),
              ("DF-GGA-X", r"ScalDFX\s+\.+\s*(\S+)"),
              ("DF-GGA-C", r"ScalDFC\s+\.+\s*(\S+)"),
              ("range separation", r"RangeSepMu\s+\.+\s*(\S+)"),
              ("perturbative correction", r"Perturbative correction\s+\.+\s*(\S+)"))
    found = {}
    with open(logfile, errors="replace") as fd:
        for line in fd:
            for name, pattern in fields:
                match = re.search(pattern, line)
                if match and name not in found:
                    found[name] = match.group(1)
    if "Exchange" not in found:
        return None

    def value(text):
        """Number formatted with %g, or the text unchanged."""
        try:
            return "%g" % float(text)
        except ValueError:
            return text

    if value(found.get("perturbative correction", "0")) == "0":
        found.pop("perturbative correction", None)
    definition = ", ".join(f"{name} {value(found[name])}" for name, _ in fields if name in found)
    names = [k for k in (keywords or []) if str(k).lower() in _ORCA_FUNCTIONAL_NAMES]
    return f"{names[0]} ({definition})" if names else definition


def freq_results_subsection(data_model: LogData, data_json, data):
    """Fill ``results.freq``: thermochemistry (entropy, enthalpy, free energy, zero-point
    correction), frequencies, IR and Raman intensities, symmetries, displacements,
    polarizabilities, anharmonicity.
    """
    try_update_value(data_model, "results.freq.entropy", data_json, ['properties', 'entropy'])
    try:
        try_update_value(data_model, "results.freq.entropy", float("%.9f" % data_json['properties']['entropy']))
    # no entropy in the log (KeyError) or None (TypeError). Bare except until 06/12/2026
    # (review step 11).
    except (KeyError, TypeError):
        pass
    
    try_update_value(data_model, "results.freq.enthalpy", data_json, ['properties', 'enthalpy'])
    try_update_value(data_model, "results.freq.free_energy", data_json, ['properties', 'energy', 'free energy'])
    # cclib: zero-point vibrational energy correction (hartree/particle), not E + ZPE
    try_update_value(data_model, "results.freq.zero_point_energy", data_json, ['properties', 'energies', 'zero-point correction'])
    # Sum of electronic and thermal energies: not provided by cclib, read in the log
    # (hartree) by logfile_to_obj
    try_update_value(data_model, "results.freq.vibrational_freq", data_json, ['vibrations', 'frequencies'])
    try_update_value(data_model, "results.freq.vibrational_int", data_json, ['vibrations', 'intensities', 'IR'])
    
    # here NWChem
    try:
        data_model.results.freq.polarizabilities = data.polarizabilities[0].tolist()
    # no polarizabilities in the log (AttributeError), an empty list (IndexError), or values
    # refused by the model (ValueError). Bare except until 06/12/2026 (review step 11).
    except (AttributeError, IndexError, ValueError):
        pass
    
    try_update_value(data_model, "results.freq.vibrational_sym", data_json, ['vibrations', 'vibration symmetry'])
    try_update_value(data_model, "results.freq.vibration_disp", data_json, ['vibrations', 'displacement'])
    
    # here Gaussian
    try_update_value(data_model, "results.freq.vibrational_anharms", data_json, ['vibrations', 'anharmonicity constants'])
    try_update_value(data_model, "results.freq.vibrational_raman", data_json, ['vibrations', 'intensities', 'raman'])

def td_results_subsection(data_model: LogData, data_json, data):
    """Fill ``results.excited_states``: energies, oscillator and rotatory strengths, symmetries,
    excitation amplitudes and transition dipoles of the excited states.
    """
    # Energies in cm-1 from the cclib attribute etenergies, for every program. The cclib JSON
    # gives ORCA's energies as a dict of spectra in hartree (e.g. "ABSORPTION SPECTRUM VIA
    # TRANSITION ELECTRIC DIPOLE MOMENTS"), which were then read as cm-1: until 24/11/2026 the
    # excited state tables and spectra of ORCA reports had wavelengths of millions of nm.
    if getattr(data, "etenergies", None) is not None:
        try_update_value(data_model, "results.excited_states.et_energies", [float(e) for e in data.etenergies])
    else:
        try_update_value(data_model, "results.excited_states.et_energies", data_json, ['transitions', 'electronic transitions'])
    try_update_value(data_model, "results.excited_states.et_oscs", data_json, ['transitions', 'oscillator strength'])
    try_update_value(data_model, "results.excited_states.et_sym",  data_json, ['transitions', 'symmetry'])
    try_update_value(data_model, "results.excited_states.et_transitions", data_json, ['transitions', 'one excited config'])
    split_deexcitations(data_model.results.excited_states)
    
    # here NWChem
    try_update_value(data_model, "results.excited_states.et_rot", data_json, ['transitions', 'rotatory strength'])
    try_update_value(data_model, "results.excited_states.et_eldips", data_json, ['transitions', 'electic transition dipoles'])
    try_update_value(data_model, "results.excited_states.et_veldips", data_json, ['transitions', 'velocity-gauge electric transition dipoles'])
    try_update_value(data_model, "results.excited_states.et_magdips", data_json, ['transitions', 'magnetic transition dipoles'])


def _total_energy(data_json: dict, data) -> tuple[float | None, str | None]:
    """Total electronic energy of the method of the log (hartree) and the name of that method.

    The coupled-cluster energy (cclib ccenergies) when there is one, otherwise the last
    Moller-Plesset energy (mpenergies: MP2 to MP5, and the total energy of a double-hybrid
    functional), otherwise the SCF energy (Hartree-Fock or DFT, dispersion included).

    Why (review finding 1.1, 02/12/2026): the report used the SCF energy alone (cclib's
    properties.energy.total, which is scfenergies[-1]). For MP2, coupled cluster and double
    hybrids this leaves out the correlation: H2O B2PLYP/def2-SVP, ORCA 6.1, -76.22474 instead of
    the FINAL SINGLE POINT ENERGY -76.28924 Eh (64.5 mEh, 40 kcal/mol), and the ionization
    potential, electron affinity and conceptual DFT indices followed. Measured on the logs of
    tests/data/gaussian/postscf and orca6/postscf (Gaussian 09 D.01, ORCA 6.1): the value taken
    here equals the program's final energy (archive block, FINAL SINGLE POINT ENERGY) for MP2,
    CCSD(T) and the double hybrids. Two cases need the patched cclib of the lab (cclib PR
    "Parse the total energy of double-hybrid functionals into mpenergies", issue #746): the
    Gaussian double hybrids (E(B2PLYP) line, not read by cclib 8fc04021, which then gives the
    SCF energy) and the dispersion energy of the ORCA double hybrids (added to scfenergies only).
    The FINAL SINGLE POINT ENERGY of ORCA is not read instead: for a TD job it is the energy of
    the excited state followed by the job (IRoot), not that of the ground state.

    Parameters
    ----------
    data_json : dict
        cclib's JSON of the log.
    data : ccData
        The same log (metadata["methods"] names the correlated methods).

    Returns
    -------
    (float or None, str or None)
        The energy and "SCF", "MP2" (to "MP5"), "double hybrid", "CCSD" or "CCSD(T)";
        (None, None) when the log has no energy.
    """
    methods = (getattr(data, "metadata", None) or {}).get("methods") or []
    energy = _hartree(data_json, ['properties', 'energy', 'coupled cluster', -1])
    if energy is not None:
        # Gaussian names the triples correction "CCSD-T", ORCA "CCSD(T)"
        return energy, "CCSD(T)" if {"CCSD(T)", "CCSD-T"} & set(methods) else "CCSD"
    energy = _hartree(data_json, ['properties', 'energy', 'moller plesset', -1, -1])
    if energy is not None:
        order = len(data_json['properties']['energy']['moller plesset'][-1]) + 1
        # a double hybrid adds its MP2-like correlation to a DFT energy (cclib: methods DFT, MP2)
        return energy, "double hybrid" if "DFT" in methods else f"MP{order}"
    energy = _hartree(data_json, ['properties', 'energy', 'total'])
    return (energy, "SCF") if energy is not None else (None, None)


def _hartree(data_json, keys):
    """Energy of cclib's JSON at keys (eV) in hartree, or None when it is absent.

    The energies used to be written in eV, then overwritten with their conversion: if the
    conversion failed, the eV value stayed without a message (total energy: bare except), or the
    reading stopped (starting energy: KeyError not caught). Review finding 1.13, 28/11/2026.
    """
    value = data_json
    try:
        for key in keys:
            value = value[key]
        # cclib wrote these energies in eV with its own factor (27.21138505): its convertor
        # undoes the conversion exactly, which a CODATA value would not (units.py, step 3b).
        return cclib.parser.utils.convertor(float(value), "eV", "hartree")
    except (KeyError, IndexError, TypeError, ValueError):
        return None


def molecule_section(data_model: LogData, data_json, data):
    """Fill ``molecule``: bonds and formula (utility_services.molecule_graph, RDKit), then
    numbers of atoms, charge, multiplicity, atomic numbers and the starting geometry and
    energy (cclib). InChI, SMILES and mass are computed once for the reference log, in
    data_enrichment.compute.
    """
    # Bonds of the last geometry (the one drawn), and the formula from the atoms themselves:
    # until 28/11/2026 the formula came from cclib, which computes it with Open Babel when Open
    # Babel is installed (and gives none otherwise).
    data_model.molecule.connectivity.atom_pairs = molecule_graph.bond_pairs(data.atomnos, data.atomcoords[-1])
    data_model.molecule.formula = molecule_graph.formula(data.atomnos, getattr(data, "charge", 0))
    # CRITICAL TODO: formula versus inchi formula
    try_update_value(data_model, "molecule.nb_atoms", data_json, ['properties', 'number of atoms'])
    try_update_value(data_model, "molecule.nb_heavy_atoms", data_json, ['atoms', 'elements', 'heavy atom count'])
    try_update_value(data_model, "molecule.charge", data_json, ['properties', 'charge'])
    try_update_value(data_model, "molecule.multiplicity", data_json, ['properties', 'multiplicity'])
    try_update_value(data_model, "molecule.atoms_Z", data_json, ['atoms', 'elements', 'number'])
    
    # masses of the program (F-SCI-5, 19/12/2026): the quasi-RRHO entropy of ORCA depends on the moments of inertia
    if getattr(data, "atommasses", None) is not None and len(data.atommasses) == len(data.atomnos):
        data_model.molecule.atoms_masses = [float(m) for m in data.atommasses]
    # try_update_value(data_model, "molecule.nuclear_spins", data.nuclearspins.tolist())
    # try_update_value(data_model, "molecule.atoms_Zeff", data.atomzeff.tolist())
    # try_update_value(data_model, "molecule.nuclear_QMom", data.nuclearqmom.tolist())
    # try_update_value(data_model, "molecule.nuclear_gfactors", data.nucleargfactors.tolist())
    try_update_value(data_model, "molecule.starting_geometry", data.atomcoords[0,:,:].tolist())
    start = _hartree(data_json, ["optimization", "scf", "scf energies", 0])
    if start is not None:
        data_model.molecule.starting_energy = start
    try_update_value(data_model, "molecule.starting_nuclear_repulsion", nuclear_repulsion_energy(data, 0))


def parameters_section(data_model: LogData, data_json, data):
    """Fill the ``comp_details`` section (computational details)."""
    # subsection : General parameters
    general_param_subsection(data_model, data_json, data)
    # subsection : Geometry 
    geometry_param_subsection(data_model, data_json, data)
    # subsection : Thermochemistry and normal modes
    freq_param_subsection(data_model, data_json, data)
    # subsection :  Excited states
    td_param_subsection(data_model, data_json, data)


def results_section(data_model: LogData, data_json, data):
    """Fill the ``results`` section."""
    # subsection : Wavefunction
    wavefunction_results_subsection(data_model, data_json, data)
    # subsection : Geometry
    geom_results_subsection(data_model, data_json, data)
    # subsection : Thermochemistry and normal modes
    freq_results_subsection(data_model, data_json, data)
    # subsection : Excited states
    td_results_subsection(data_model, data_json, data)


def metadata_section(logfile, data_model: LogData, data_json, data):
    """Fill the ``metadata`` section: parser version, name of the step file, and whether the
    log has MO coefficients (``discretizable``).
    """
    data_model.metadata.parser_version = scanlog_version
    data_model.metadata.log_file = os.path.basename(logfile)
    data_model.metadata.discretizable = False
    if data_model.results.wavefunction.MO_coefs != None:
        data_model.metadata.discretizable = True


def full_report(logfile, data_json, data):
    """Build the LogData model of one step from its cclib data.

    Parameters
    ----------
    logfile : str
        Step file.
    data_json : dict
        cclib result as JSON (cclib writejson).
    data : cclib ccData

    Returns
    -------
    LogData
    """
    data_model = LogData()
    
    # section : Molecule
    molecule_section(data_model, data_json, data)
    # section : Computational details
    parameters_section(data_model, data_json, data)
    # section : Results
    results_section(data_model, data_json, data)
    # section : Metadata
    metadata_section(logfile, data_model, data_json, data)
    
    return data_model


# Types of steps given step by step (Thomas Cauchy, 20/12/2026; validation/step_types_20261220/PLAN.md). What each
# YAML type claims of its step, read through cclib (kinds_read): an optimization, frequencies, excited states. The
# declaration keeps what the log cannot tell (td or td_es, sp or sp_es, ground or excited optimization); nmr is not
# checked. Measured on the 203 logs of tests/data (census_kinds.txt of that folder): the three kinds describe every
# step, including the Freq step that Gaussian adds by Link1 after an optimization (its own route, without opt) and
# the first step of a Gaussian opt freq job (freq in its route, but no frequencies).
TYPE_KINDS = {"opt": {"opt"}, "freq": {"freq"}, "td": {"td"}, "td_es": {"td"}, "opt_es": {"opt", "td"},
              "freq_es": {"freq", "td"}, "sp": set(), "sp_es": set()}
SINGLE_POINT_TYPES = {"sp", "sp_es"}


def kinds_read(data: cclib.parser.data.ccData) -> list[str]:
    """What a step is, read through cclib: "opt" when its route (Gaussian) or keywords (ORCA) ask for an optimization
    (a word that starts or ends with opt: opt=(ts,calcfc), TightOpt, OptTS), "freq" when it has frequencies (cclib
    vibfreqs), "td" when it has excited states (cclib etenergies); [] for a single point.

    Parameters
    ----------
    data : cclib ccData
        One step (split_logfile).

    Returns
    -------
    list of str
        "opt", "freq", "td" in that order, those read; [] for a single point.
    """
    words = []
    for keyword in data.metadata.get("keywords") or []:
        words += re.split(r"[\s/,()=]+", str(keyword).lower())
    kinds = []
    if any(word.startswith("opt") or word.endswith("opt") for word in words if word):
        kinds.append("opt")
    if getattr(data, "vibfreqs", None) is not None:
        kinds.append("freq")
    if getattr(data, "etenergies", None) is not None:
        kinds.append("td")
    return kinds


def _fits(types: list[str], kinds: list[str]) -> bool:
    """Whether a step whose kinds read are ``kinds`` can have the YAML types ``types``: every kind a type claims is
    read, and a single point (sp, sp_es) is neither an optimization nor a frequency job; it may have excited states
    (the TD of a cLR or external-iteration single point). nmr is not checked.

    The two single-point types differ in the charge check (quality_check_engine.conformity.tests): sp, a single point
    of an ion or of the neutral molecule in another medium, is exempt from the charge and multiplicity checks; sp_es,
    the ground state in the solvent frozen by an excited state of the same molecule, is checked like the other logs."""
    for t in types:
        if t not in TYPE_KINDS:
            continue
        if not TYPE_KINDS[t] <= set(kinds) or (t in SINGLE_POINT_TYPES and {"opt", "freq"} & set(kinds)):
            return False
    return True


def _orders_that_fit(types: list[str], kinds: list[list[str]], limit: int = 2) -> list[tuple[str, ...]]:
    """Distinct orders of ``types`` whose type k fits step k (_fits), in alphabetical order; at most ``limit``.

    Why: the permutations of the list were tried one by one until 21/12/2026 (Codex review of ce581b5, finding F2):
    repeated types gave the same order many times, and 12 steps meant 479 001 600 permutations. Here a type is put
    at step k only if it fits that step, each distinct type once per step, and the search stops at ``limit`` orders
    (two is enough to stop the report: ambiguity); a set of remaining types that fits no end of the list is not
    tried again from the same step.
    """
    remaining = {t: types.count(t) for t in sorted(set(types))}
    found, order, dead = [], [], set()

    def search(k: int) -> bool:
        """Whether an order of the remaining types fits steps k, k+1, ...; adds the orders found."""
        if k == len(kinds):
            found.append(tuple(order))
            return True
        state = (k, tuple(remaining.values()))
        if state in dead:
            return False
        any_fit = False
        for t in remaining:
            if remaining[t] and _fits([t], kinds[k]):
                remaining[t] -= 1
                order.append(t)
                any_fit |= search(k + 1)
                order.pop()
                remaining[t] += 1
                if len(found) >= limit:
                    return True
        if not any_fit:
            dead.add(state)
        return any_fit

    search(0)
    return found


def step_types(types: list[str], kinds: list[list[str]], logfile: str) -> list[list[str]]:
    """The YAML types of each step of a log file, checked against what each step is.

    As many steps as types: step k gets type k when that order fits what is read (even if another order fits too:
    [td, td_es] on two steps with excited states); when it does not and exactly one other order does, that order is
    used, with a warning. One step: it gets every type, checked together (ORCA Opt Freq in one job; a Gaussian file
    whose next steps did not terminate, so that [opt, freq] on its only completed optimization stops). The report
    stops when the types do not fit the steps, when the YAML order does not fit and several other orders do, or when
    the numbers of steps and types differ.

    Why (Thomas Cauchy, 20/12/2026): QuChemReport was meant to type the steps in the order of the list; from 06/09/2025
    (5ece197) to 20/12/2026 every step got the whole list, so that the Freq step of a Gaussian Link1 file was also an
    optimization (a candidate of the energy zero, Codex review of 71405f4, finding B1), and a list with sp exempted
    every step of its file from the charge check: a cation single point declared [opt, sp] became the reference, and
    both steps of an optimization followed by a cation single point escaped the check. Users can give the types in
    the wrong order: a single order that fits is taken ("si un seul ordre correspond, on inverse pour coller à ce qui
    est détecté"), an ambiguity stops ("en cas d'ambiguïté, arrêter et demander la clarification").

    Parameters
    ----------
    types : list of str
        The types of the YAML entry.
    kinds : list of list of str
        kinds_read of each step.
    logfile : str
        For the messages.

    Returns
    -------
    list of list of str
        The types of each step.

    Raises
    ------
    ScanlogException
        The types do not fit the steps, or several orders fit.
    """
    name = os.path.basename(logfile)
    read = "; ".join(f"step {k + 1}: {', '.join(found) or 'single point'}" for k, found in enumerate(kinds))
    given = f"[{', '.join(types)}]"
    if len(kinds) == 1:
        if _fits(types, kinds[0]):
            return [list(types)]
        raise ScanlogException(f"'{name}' does not match its type {given} in the YAML file: read {read}. "
                               "Give the type of what the log contains (opt, freq, td, sp, with _es for an excited "
                               "state).")
    if len(kinds) != len(types):
        raise ScanlogException(f"'{name}' has {len(kinds)} steps ({read}) and {len(types)} type(s) {given} in the "
                               "YAML file: give one type per step, in the order of the steps.")
    if all(_fits([t], k) for t, k in zip(types, kinds)):
        return [[t] for t in types]
    orders = _orders_that_fit(types, kinds)
    if len(orders) == 1:
        messages.warning(f"'{name}': the types {given} of the YAML file do not follow its steps ({read}); "
                         f"the order read is used: [{', '.join(orders[0])}].")
        return [[t] for t in orders[0]]
    why = "no order of these types fits them" if not orders else \
        "several orders fit them, among them " + " and ".join(f"[{', '.join(o)}]" for o in orders)
    raise ScanlogException(f"'{name}': the types {given} of the YAML file and its steps ({read}): {why}. Give the "
                           "type of each step, in the order of the steps.")


def logfile_to_obj(logfile):
    """Read one step file into a LogData model.

    cclib reads the log; RDKit perceives the bonds of the last geometry. The sum of
    electronic and thermal energies and, for ORCA, the functional are read in the log.

    Parameters
    ----------
    logfile : str
        Step file (split_logfile).

    Returns
    -------
    LogData
    """
    # The warnings of cclib go to quchemreport.log only (messages.cclib_stream; Thomas Cauchy's
    # decision of 06/12/2026); until then its default level (errors) printed them on stderr.
    data = cclib.parser.ccopen(logfile, loglevel=logging.WARNING, logstream=messages.cclib_stream).parse()
    data.quchemreport_logfile = os.path.basename(logfile)  # for messages only
    data_json = json.loads(data.writejson())
    # construct raw data object 
    data_model = full_report(logfile, data_json, data)
    data_model.metadata.kinds_read = kinds_read(data)
    thermal = _electronic_thermal_energy(logfile)
    if thermal is not None:
        data_model.results.freq.electronic_thermal_energy = thermal
    # cclib reads no functional from ORCA logs: without it the 'theory' test could not
    # see two different functionals
    general = data_model.comp_details.general
    if general.functional is None and general.package == "orca":
        general.functional = _orca_functional(logfile, data.metadata.get("keywords"))
    # Spin-orbit coupling: not read by cclib (see parser_engine.orca_soc)
    if general.package == "orca":
        data_model.results.excited_states.soc = read_orca_soc(logfile)
    _unrestricted_states(logfile, data_model)
    return data_model


# Name of the multiplicity in the state symmetries (as cclib writes 'Singlet-A', 'Triplet-B2')
MULTIPLICITY_NAMES = {1: "Singlet", 2: "Doublet", 3: "Triplet", 4: "Quartet", 5: "Quintet"}
_S2_GAUSSIAN = re.compile(r"^ Excited State\s+\d+:.*<S\*\*2>=\s*(-?\d+\.\d+)")
_S2_ORCA = re.compile(r"^STATE\s+\d+:\s+E=.*<S\*\*2>\s*=\s*(-?\d+\.\d+)")


def _unrestricted_states(logfile, data_model):
    """Multiplicity names and <S^2> of the excited states of an open-shell reference.

    cclib gives no multiplicity for these states ('3.002-?Sym' for Gaussian, the multiplicity
    estimated from <S^2>; '???' for ORCA), so they had no S/T label and their spin
    contamination did not appear in the report (O2, 26/11/2026). A TD-DFT from an open-shell
    reference only gives excitations that keep the spin projection: the states are named after
    the multiplicity of the reference (triplet O2: T1, T2...), and <S^2>, read in the log
    (the last values: an optimization prints one TD per step), shows how far each one is from
    a pure spin state."""
    es = data_model.results.excited_states
    mult = data_model.molecule.multiplicity
    if not es.et_sym or not mult or mult == 1 or any("Singlet" in str(x) or "Triplet" in str(x) for x in es.et_sym):
        return
    name = MULTIPLICITY_NAMES.get(mult)
    if name is None:
        return
    spatial = [str(x).split("-", 1)[1] if "-" in str(x) else "" for x in es.et_sym]
    es.et_sym = [f"{name}-{sym}" if sym and sym not in ("?Sym", "???") else name for sym in spatial]
    pattern = _S2_ORCA if data_model.comp_details.general.package == "orca" else _S2_GAUSSIAN
    try:
        with open(logfile, errors="replace") as fd:
            values = [float(m.group(1)) for m in map(pattern.match, fd) if m]
    except OSError:
        return
    n = len(es.et_sym)
    if len(values) >= n:
        es.et_s2 = values[-n:]


def quality_check_lvl2(data_model: LogData, program):
    """Mark the model as archivable when it has a total energy (``metadata.archivable``; kept
    from the database version of the parser, not used by the report).
    """
    qual = "True"
    qual2 = "True"
    
    # if not "basis_set_md5" in res_json["comp_details"]["general"].keys():
    #     qual = "False"
    if data_model.results.wavefunction.total_molecular_energy == None:
        qual = "False"
    # if OPT then res_json["results"]["wavefunction"]["MO_coefs"] needed
    # if 'OPT' in res_json["comp_details"]["general"]["job_type"]:
    #     if "MO_coefs" in res_json["results"]["wavefunction"].keys():
    #         qual2 = "True"
            # # If only OPT then qual = False (not archivable) ???
            # if len(res_json["comp_details"]["general"]["job_type"]) == 1:
            #     qual = "False"
    # TODO: mandatory job_type, package & package_version for import policy
    
    data_model.metadata.archivable = qual
    data_model.metadata.archivable_for_new_entry = qual2
    
    messages.debug(">>> START QC lvl2 <<<")
    messages.debug("File:", data_model.metadata.log_file)
    messages.debug("Job type:", data_model.comp_details.general.job_type)
    messages.debug("Archivable:", data_model.metadata.archivable)
    messages.debug("Archivable for new entry:", data_model.metadata.archivable_for_new_entry)
    messages.debug(">>> END QC lvl2 <<<\n")


def process_logfile(config: Config, logfile, logfile_idx, log_storage_path=""):
    """Split and read one log file of the YAML file.

    Each step gets its types (step_types: step k the k-th type of the YAML entry, checked against what the step
    is, kinds_read; the only order that fits when the YAML order does not, with a warning; a file of one step
    every type of the entry) and the index of its YAML entry (``metadata.config_idx``); a note gives the types of
    the steps when the file has several.

    Parameters
    ----------
    config : Config
    logfile : str
    logfile_idx : int
        Index of the log file in ``config.logfiles``.
    log_storage_path : str, optional
        Folder of the step files.

    Returns
    -------
    log_files : list of str
        Step files.
    data_list : list of LogData
        One model per step.

    Raises
    ------
    ScanlogException
        No completed calculation in the file (message naming the missing termination
        line), a step that cclib cannot read, or types that do not fit the steps (step_types).
    """
    program = config.program

    log_files = split_logfile(
        logfile, program, log_storage_path=log_storage_path
    )
    if not log_files:
        termination_markers = {
            "gaussian": "Normal termination",
            "orca": "Timings for individual modules:",
            "gamess": "TERMINATED NORMALLY",
        }
        marker = termination_markers.get(program)
        if marker:
            raise ScanlogException(
                f"No completed {program} calculation found in '{logfile}': "
                f"the termination marker '{marker}' is missing. "
                "The calculation may have been interrupted or the output file may be incomplete; "
                "check the end of the log and the calculation status."
            )
        raise ScanlogException(f"No completed calculation found in '{logfile}'.")
    data_list = []
    file_version = None     # version of the program: in the first step only for Gaussian (below)
    
    models = []
    for step, log in enumerate(log_files):
        try:
            models.append(logfile_to_obj(log))
        except ScanlogException:
            raise
        except Exception as err:
            # traceback: cli.py, as above
            raise ScanlogException(
                f"Reading of '{logfile}' (step {step + 1}/{len(log_files)}) failed in cclib: "
                f"{type(err).__name__}: {err}. Check this log file (or remove it from the YAML file)."
            ) from err
    types = step_types(config.logfiles[logfile_idx].type, [m.metadata.kinds_read for m in models], logfile)
    if len(log_files) > 1:
        messages.note(f"'{logfile}' contains {len(log_files)} steps; each one is read as a separate log, with its "
                      "type: " + ", ".join(f"step {k + 1} {', '.join(t)}" for k, t in enumerate(types)) + ".")
    for step, data_model in enumerate(models):
        data_model.metadata.config_idx = logfile_idx
        # Name shown in the report and messages: the file given in the YAML file, not the
        # temporary step file (OPT_step_0.log), with the step for multi-step logs
        data_model.metadata.log_file = os.path.basename(logfile) + (
            f" (step {step + 1})" if len(log_files) > 1 else "")
        data_model.comp_details.general.job_type = types[step]
        # Gaussian prints its version once, in the header of the first step: the default grid of the steps after a
        # Link1 is named with the version of the file. Found on 17/12/2026 by the snapshots hcn_ts and camphor_g09:
        # "Gaussian default" beside "Gaussian 09 default" was shown as a difference between the logs (same cause as
        # the version check, conformity.extract_data_models, 12/12/2026).
        general = data_model.comp_details.general
        file_version = file_version or general.package_version
        if general.package_version is None and (general.integration_grid or "").endswith(GRID_NOT_PRINTED):
            general.integration_grid = default_grid_label(file_version)
        # job_type_guess(res_json) # jobtype logique replaced and metadata.discretizable moved over to metadata section
        quality_check_lvl2(data_model, program)
        # A log without any SCF energy (cclib scfenergies) is not the output of an electronic-structure
        # calculation (Thomas Cauchy, 14/12/2026): the openCOSMO-RS output of ORCA 6.1 (tests/data/orca6/solvent/
        # SP_COSMORS) writes its calculations to other files, and cclib reads in it only coordinates (those of
        # the solvent, H2 for water). Alone or as the reference the report stops; among other files it is
        # left out, with a warning.
        if data_model.results.wavefunction.total_molecular_energy is None:
            what = (f"'{data_model.metadata.log_file}' has no SCF energy (cclib): it is not the output of an "
                    "electronic-structure calculation")
            if len(config.logfiles) == 1 or config.logfiles[logfile_idx].reference:
                raise ScanlogException(f"{what}. A workflow that writes its calculations to other files "
                                       "(openCOSMO-RS of ORCA) is read from those files.")
            messages.warning(f"{what}: it is left out of the report.")
            continue
        # A log whose level of theory is not read (no functional and no method, or "DFT" without the
        # functional: log_data.level_of_theory) cannot be compared with other logs (conformity.check_theory).
        # Rule of Thomas Cauchy (14/12/2026, audit F-SCI-2): what matters is not to mix heterogeneous data.
        # Alone in the YAML file (its steps included), it gives a report, with a warning; among other files
        # it is left out, with a warning; as the reference among other files, the report stops (leaving
        # out every other file would silently drop most of what was asked).
        if level_of_theory(data_model.comp_details.general) is None:
            what = (f"neither the functional nor the method of '{data_model.metadata.log_file}' is read "
                    f"(cclib: method {data_model.comp_details.general.last_theory or 'none'}, no functional)")
            if len(config.logfiles) == 1:
                messages.warning(f"{what}: the report is made from this log file alone, whose level of theory "
                                 "is not checked.")
            elif config.logfiles[logfile_idx].reference:
                raise ScanlogException(
                    f"The reference log: {what}, so the level of theory of the other log files cannot be "
                    "checked against it. Make the report of this log file alone, or choose another "
                    "reference log.")
            else:
                messages.warning(f"{what}, so its level of theory cannot be compared with that of the other "
                                 "log files: it is left out of the report.")
                continue
        data_list.append(data_model)
        
    return (log_files, data_list)


def process_logfile_list(config: Config, log_storage_path=""):
    """Split and read all the log files of the YAML file, in their order.

    Parameters
    ----------
    config : Config
    log_storage_path : str, optional

    Returns
    -------
    log_files : list of str
    data_list : list of LogData
        The parsed models, several per multi-step log file.
    """
    logfilelist = [str(l.path.resolve()) for l in config.logfiles]
    
    data_list = []
    log_files = []
    
    for logfile_idx, logfile in enumerate(logfilelist):
        l, d = process_logfile(
            config, logfile, logfile_idx, log_storage_path=log_storage_path
        )
        log_files += l
        data_list += d

    # Two YAML entries with the same file name (OPT.log of two folders): add the folder
    names = [os.path.basename(f) for f in logfilelist]
    for model in data_list:
        logfile = logfilelist[model.metadata.config_idx]
        if names.count(os.path.basename(logfile)) > 1:
            model.metadata.log_file = os.path.join(os.path.basename(os.path.dirname(logfile)),
                                                   model.metadata.log_file)

    align_atom_order(data_list, config)
    return (log_files, data_list)


def align_atom_order(data_list, config: Config) -> None:
    """Put the atoms of every ground-state log in the order of the reference (atom_order), in place.

    Only logs with the same atoms in another order and the same conformer are reordered
    (atom_order.atom_permutation); the others are left as read, and the conformity checks judge
    them. Optimized excited states have their own geometry and are left out (the maintainer set
    them aside on 06/12/2026, audit point A2).

    The atoms are put in the order of the step of the reference entry that is an optimization or a
    frequency calculation (the step that conformity.reference_model_index takes), not of its first
    step, which can be the single point of an ion at another geometry (Codex review of ce581b5,
    finding B1, 21/12/2026). The steps of one file list the atoms in the same order, so this changes
    the result only when that single point is another conformer.
    """
    ground = [m for m in data_list if not EXCITED_GEOMETRY_TYPES & set(m.comp_details.general.job_type or [])
              and m.results.geometry.elements_3D_coords is not None]
    reference_idx = next((i for i, entry in enumerate(config.logfiles) if entry.reference), None)
    of_entry = [m for m in ground if m.metadata.config_idx == reference_idx]
    reference = next((m for m in of_entry if {"opt", "freq"} & set(m.comp_details.general.job_type or [])),
                     of_entry[0] if of_entry else ground[0] if ground else None)
    if reference is None:
        return
    for model in ground:
        if model is reference or list(model.molecule.atoms_Z) == list(reference.molecule.atoms_Z):
            continue
        perm = atom_order.atom_permutation(reference.molecule.atoms_Z, reference.results.geometry.elements_3D_coords,
                                           model.molecule.atoms_Z, model.results.geometry.elements_3D_coords)
        if perm is not None:
            atom_order.reorder_atoms(model, perm)
            messages.note(f"the atoms of {model.metadata.log_file} are listed in another order than in "
                          f"{reference.metadata.log_file}: they are put in the order of "
                          f"{reference.metadata.log_file} (same conformer).")
