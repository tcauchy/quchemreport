#! /usr/bin/env python3
## -*- encoding: utf-8 -*-

## Functions for calculating molecular orbitals and electron density differences.
"""Grid computations: molecular orbitals, densities, density differences, electrostatic potential,
Fukui functions, and conceptual DFT indices.

Orbitals and densities are evaluated on a regular grid (bohr) that covers the molecule with a
5 bohr margin, with a step of obk_step (0.075 bohr) by default. The evaluation engine is
QMCkl (qmckl_backend) by default; the former engine, orbkit, can be selected with the
environment variable ``QUCHEMREPORT_ORBITAL_BACKEND=orbkit`` (for comparisons; it does not
handle mixed Cartesian/spherical basis sets nor the core correction of the MEP).

Effective core potentials are taken into account through the core electrons read by cclib:
the nuclear charges seen by the orbitals are Z minus the core electrons (nuclear_charges), and
inconsistent electron counts are detected before any grid is computed (electron_count_error).
"""

import os
import re
import numpy as np
from quchemreport.utility_services.units import a0_to_A, ea0_to_D, a0_to_pm, Eh_to_eV, eA_to_D
from quchemreport.utility_services.parameters import obk_step

from quchemreport.utility_services.log_data import LogData

## Grid evaluation of orbitals and densities: "qmckl" (default) or "orbkit" (former engine,
## kept for comparison). orbkit is only imported when it is selected.
ORBITAL_BACKEND = os.environ.get("QUCHEMREPORT_ORBITAL_BACKEND", "qmckl").lower()
if ORBITAL_BACKEND not in ("qmckl", "orbkit"):
    raise ValueError(f"Unknown QUCHEMREPORT_ORBITAL_BACKEND {ORBITAL_BACKEND!r} (qmckl or orbkit)")
if ORBITAL_BACKEND == "orbkit":
    from orbkit import core
    ## Patched version of orbkit.read to read a json
    from quchemreport.data_enrichment import json2orbkit
else:
    from quchemreport.data_enrichment import qmckl_backend


def _use_qmckl():
    """Whether the QMCkl engine is used (QUCHEMREPORT_ORBITAL_BACKEND, qmckl by default)."""
    return ORBITAL_BACKEND == "qmckl"


def nuclear_charges(data_model: LogData):
    """Nuclear charges seen by the valence electrons: Z minus the core electrons replaced by an
    effective core potential (cclib coreelectrons; 0 for all-electron basis sets)."""
    Z = np.asarray(data_model.molecule.atoms_Z, dtype=float)
    core = data_model.comp_details.general.core_electrons_per_atoms
    return Z - np.asarray(core, dtype=float) if core is not None and len(core) == len(Z) else Z


def valence_electrons(data_model: LogData):
    """Electrons described by the orbitals: sum(Z) - ECP core electrons - charge."""
    return int(round(np.sum(nuclear_charges(data_model)))) - data_model.molecule.charge


def electron_count_error(data_model: LogData):
    """None if the occupied orbitals (HOMO indexes) hold valence_electrons(); otherwise a message.
    A mismatch means, for instance, ECP core electrons that cclib did not read: the density
    would then be built on the wrong orbitals."""
    homos = data_model.results.wavefunction.homo_indexes
    if not homos:
        return None
    if len(homos) == 1:   # restricted, ROHF included: the HOMO is the highest singly occupied MO
        held = 2 * (homos[0] + 1) - (data_model.molecule.multiplicity - 1)
    else:
        held = sum(h + 1 for h in homos)
    expected = valence_electrons(data_model)
    if held == expected:
        return None
    return (f"the occupied orbitals hold {held} electrons but sum(Z) - core electrons - charge = {expected} "
            "(effective core potential not read by cclib?)")


def _mo_index(label, homo):
    """Zero-based MO index from an int or a label such as 'homo', 'lumo+2' (orbkit syntax)."""
    if isinstance(label, (int, np.integer)):
        return int(label)
    m = re.fullmatch(r"(homo|lumo)\s*([+-]\s*\d+)?", str(label).strip().lower())
    if m is None:
        raise ValueError(f"Unsupported MO label {label!r}")
    offset = int(m.group(2).replace(" ", "")) if m.group(2) else 0
    return homo + offset + (1 if m.group(1) == "lumo" else 0)

from scipy import signal as sg

## Get grid parameters and initialize grid
def _init_ORB_grid(data, grid_step=obk_step, over_s=5):
    """Grid of orbkit around the molecule (orbkit engine only).

    Parameters
    ----------
    data : orbkit QCinfo
    grid_step : float, optional
        Step of the grid (bohr).
    over_s : float, optional
        Margin around the atoms (bohr).

    Returns
    -------
    X, Y, Z : numpy.ndarray
        Meshgrids of the points (numpy.mgrid, bohr).
    """

    from orbkit import grid

    ## Reinitialization of the grid
    grid.is_initialized=False

    ## Spacing/Number of points
    grid.delta_ = [grid_step]*3

    grid.max_ = np.around(np.amax(data.geo_spec, axis=0) + over_s)
    grid.min_ = np.around(np.amin(data.geo_spec, axis=0) - over_s)

    grid.init(force=True)

    ## The meshgrid MUST be generated in this manner,
    ## in order to be maximally consistent with ORBKIT
    ## which uses numpy.arange to generate its grid
    ## (i.e. start:stop+step:step)
    X, Y, Z = np.mgrid[grid.min_[0] : grid.max_[0] + grid.delta_[0] : grid.delta_[0],
                       grid.min_[1] : grid.max_[1] + grid.delta_[1] : grid.delta_[1],
                           grid.min_[2] : grid.max_[2] + grid.delta_[2] : grid.delta_[2]]

    ## NOTICE: numpy.arange does not return consistent results if step is a float,
    ## specifically if (stop - start)/step overflows, resulting in
    ## arange(start, stop, step)[-1] > stop

    return X, Y, Z

## Calculations
def MO(data_model: LogData, MO_list, spin="none", grid_step=obk_step, nproc=4):
    """Molecular orbitals of a model on the grid.

    Parameters
    ----------
    data_model : LogData
        Model with the basis set and the MO coefficients.
    MO_list : list of int or str
        Orbitals: 0-based indexes, or labels such as ``"homo"``, ``"lumo+2"``.
    spin : str, optional
        ``"alpha"``, ``"beta"`` (unrestricted calculations) or ``"none"`` (restricted).
    grid_step : float, optional
        Step of the grid (bohr).
    nproc : int, optional
        Threads.

    Returns
    -------
    MOs : numpy.ndarray
        One grid per orbital, shape (len(MO_list), nx, ny, nz).
    X, Y, Z : numpy.ndarray
        Meshgrids of the points (bohr).
    """

    if _use_qmckl():
        wf = qmckl_backend.Wavefunction(data_model, nproc=nproc)
        X, Y, Z = wf.grid(grid_step)
        spin_index = 1 if spin == "beta" else 0
        homo = data_model.results.wavefunction.homo_indexes[spin_index]
        return wf.mo([_mo_index(i, homo) for i in MO_list], spin_index, X, Y, Z), X, Y, Z

    ## Prepare data for ORBKIT
    qc = json2orbkit.convert_data(data_model, all_mo=True)
    X, Y, Z = _init_ORB_grid(qc, grid_step=grid_step)

    ## Get list of orbitals
    ## In the 1.1 version of orbkit, for unrestricted calculations, both alpha and beta orbitals are mixed in the same array !
    if spin == "none":
        qc.mo_spec = qc.mo_spec.select(MO_list)
    elif spin == "alpha":
        # get correct orbkit index for spinorbital. In fact for restricted calculations alpha_index will work and beta_index will always be zero.
        print("List of selected alpha orbitals:", MO_list)
        # Use  orbkit sort function in order to force the MO to be sorted by energy before getting the OM indices. 
        qc.mo_spec.sort_by_energy()
        MO_list_alpha = [qc.mo_spec.alpha_index[i] for i in MO_list] # seems to get a wrong answer. And orbkit seems to reorder the orbitals  during process !
        print('orbkit MO list', MO_list_alpha)
        qc.mo_spec = qc.mo_spec.select(MO_list_alpha)
    elif spin == "beta":
        # get correct orbkit index for spinorbital
        print("List of selected beta orbitals:", MO_list)
        qc.mo_spec.sort_by_energy()
        MO_list_beta = [qc.mo_spec.beta_index[i] for i in MO_list]
        qc.mo_spec = qc.mo_spec.select(MO_list_beta)
    else:
        print("Unknown spin detected. Treated as a restricted calculation!")
        qc.mo_spec = qc.mo_spec.select(MO_list)
        
    

    ## Calculate
    out = core.rho_compute(qc, calc_mo=True, numproc=nproc)

    return out, X, Y, Z


def nto_pair(data_model: LogData, hole, electron, grid_step=obk_step, nproc=4, reduction=1):
    """Discretize two NTOs expressed in the reference atomic-orbital basis.

    reduction=k keeps every k-th point of the grid (the points are those of the
    full grid; with qmckl only these points are evaluated)."""
    coefficients = [np.asarray(hole, dtype=float), np.asarray(electron, dtype=float)]
    if any(len(c) != data_model.comp_details.general.basis_set_size for c in coefficients):
        raise ValueError("NTO coefficients do not match the reference basis")
    s = (slice(None, None, max(1, int(reduction))),) * 3
    if _use_qmckl():
        wf = qmckl_backend.Wavefunction(data_model, nproc=nproc)
        X, Y, Z = (g[s] for g in wf.grid(grid_step))
        return wf.orbitals(np.array(coefficients), X, Y, Z), X, Y, Z

    from orbkit.orbitals import MOClass
    qc = json2orbkit.convert_data(data_model, all_mo=True)
    X, Y, Z = _init_ORB_grid(qc, grid_step=grid_step)
    qc.mo_spec = MOClass([
        {"coeffs": coefficients[0], "energy": 0.0, "occ_num": 1.0, "sym": "1.A"},
        {"coeffs": coefficients[1], "energy": 1.0, "occ_num": 0.0, "sym": "2.A"},
    ])
    qc.mo_spec.update()
    out = np.asarray(core.rho_compute(qc, calc_mo=True, numproc=nproc))
    return out[(slice(None),) + s], X[s], Y[s], Z[s]



def _density_difference_MOs(et_transitions):
    """Orbitals involved in the excitation amplitudes, to compute each of them once.

    Parameters
    ----------
    et_transitions : list
        Excitation amplitudes of the states (cclib etsecs): for each state, a list of
        ((orbital, spin), (orbital, spin), coefficient).

    Returns
    -------
    MO_list_alpha, MO_list_beta : list of int
        Sorted 0-based indexes of the alpha and beta orbitals involved.
    """

    # For restricted, there is only alpha MOs. 
    # Cclib excited transition format : The singly-excited configurations is a list (for each electronic transition from the reference ground state) of lists (for each singly-excited configuration) with three members each: 
    #a tuple (moindex, alpha/beta), which indicates the MO where the transition begins
    #a tuple (moindex, alpha/beta), which indicates the MO where the transition ends
    #a float (which can be negative), the coefficient of this singly-excited configuration
    #In these tuples, the value of alpha/beta is 0 or 1, respectively. For a restricted calculation, this value is always 0, although some programs (GAMESS) sometimes print coefficients for both alpha and beta electrons.
    #The excitation coefficient is always converted to its unnormalized value by cclib - so the sum of the squared coefficients of all alpha and beta excitations should be unity. It is important to keep in mind, however, that only the square of the excitation coefficient has a physical meaning, and its sign depends on the numerical procedures used by each program.

    # Separate alpha and beta orbitals    
    MOs_alpha = []
    MOs_beta = []

    ## Get all MOs involved in transitions
    for n_t, transitions in enumerate(et_transitions):
        for n_st, subtrans in enumerate(et_transitions[n_t]):
            # seperate alpha and beta orbitals
            # Starting orbitals
            if subtrans[0][1] == 0:
                MOs_alpha.append(subtrans[0][0])
            elif subtrans[0][1] == 1:
                MOs_beta.append(subtrans[0][0])
            else :
                print("Unrecognised spin in TD transition")
                # treat by default as alpha orbital
                MOs_alpha.append(subtrans[0][0])
            # Ending orbitals
            if subtrans[1][1] == 0:
                MOs_alpha.append(subtrans[1][0])
            elif subtrans[1][1] == 1:
                MOs_beta.append(subtrans[1][0])
            else :
                print("Unrecognised spin in TD transition")
                # treat by default as alpha orbital
                MOs_alpha.append(subtrans[1][0])

    # Get all unique MO involved   
    MOs_alpha = list(set(MOs_alpha))
    MOs_alpha.sort()
    MOs_beta = list(set(MOs_beta))
    MOs_beta.sort()
   
    return MOs_alpha, MOs_beta

# Smallest excitation amplitude |X| of the orbital pairs used for the Tozer Lambda (weight
# 1 % with cclib's normalization; by default Gaussian prints |X| >= 0.1 before the sqrt(2) of
# cclib, i.e. 0.14 here, and ORCA weights above 1 %): Lambda needs the two orbitals of
# each pair on the grid, and a log printed with all the amplitudes (Gaussian IOp(9/40=4), about
# 400 per state for HCFClBr) would need nearly every orbital (more than 10 minutes and 6 GB for
# 10 states, 27/11/2026).
EDD_MIN_AMPLITUDE = 0.1


def edd_amplitudes(transitions):
    """Main amplitudes of a state (for Lambda): |X| >= EDD_MIN_AMPLITUDE, or the largest one
    when none reaches it."""
    kept = [t for t in transitions if np.isfinite(t[2]) and abs(t[2]) >= EDD_MIN_AMPLITUDE]
    finite = [t for t in transitions if np.isfinite(t[2])]
    if not kept and finite:
        kept = [max(finite, key=lambda t: abs(t[2]))]
    return kept


# Share of the total weight kept in the orbitals of the transition and difference densities
# (the rest changes the dipoles, d_CT and q_CT by less than 0.1 %), and their largest number
ORBITALS_KEPT = 1.0 - 1.0e-5
ORBITALS_MAX = 20


def _amplitude_matrices(transitions, deexcitations):
    """Per spin: occupied and virtual orbital indexes and the matrices X and Y (occ x vir)."""
    entries = {}
    for kind, amplitudes in ((0, transitions), (1, deexcitations)):
        for (i, si), (a, sa), c in amplitudes:
            if si != sa or not np.isfinite(c):
                continue
            entries.setdefault(si, []).append((kind, i, a, float(c)))
    matrices = {}
    for spin, items in entries.items():
        occ = sorted({i for _, i, _, _ in items})
        vir = sorted({a for _, _, a, _ in items})
        xy = np.zeros((2, len(occ), len(vir)))
        for kind, i, a, c in items:
            xy[kind, occ.index(i), vir.index(a)] += c
        matrices[spin] = (occ, vir, xy[0], xy[1])
    return matrices


def _kept(values):
    """Indexes of the largest values carrying ORBITALS_KEPT of their sum (at most ORBITALS_MAX)."""
    order = np.argsort(-values)
    total, kept, out = float(np.sum(values)), 0.0, []
    for k in order:
        if out and (kept >= ORBITALS_KEPT * total or len(out) >= ORBITALS_MAX):
            break
        out.append(int(k))
        kept += float(values[k])
    return out


def transition_orbital_pairs(transitions, deexcitations, mo_coefficients, homos=None):
    """Pairs (sigma, hole, electron) whose products sum to the transition density
    sum_ia (X_ia + Y_ia) phi_i phi_a of one state, spin by spin: singular value decomposition
    of the matrix X + Y (natural transition orbitals of the transition density), hole and
    electron as AO coefficient rows. The pairs carrying ORBITALS_KEPT of sum sigma^2 are kept:
    the transition density then needs 2 to 10 orbitals on the grid instead of all the orbitals
    of the printed amplitudes (about 100 for HCFClBr with IOp(9/40=4))."""
    candidates = []
    for spin, (occ, vir, x, y) in _amplitude_matrices(transitions, deexcitations).items():
        coefficients = np.asarray(mo_coefficients[min(spin, len(mo_coefficients) - 1)], dtype=float)
        u, sigma, vh = np.linalg.svd(x + y, full_matrices=False)
        for k, value in enumerate(sigma):
            candidates.append((float(value), u[:, k] @ coefficients[occ], vh[k, :] @ coefficients[vir]))
    if not candidates:
        return []
    keep = _kept(np.array([v * v for v, _, _ in candidates]))
    return [candidates[k] for k in keep]


def attachment_detachment(transitions, deexcitations, mo_coefficients):
    """Orbitals (weight, AO coefficient row) of the attachment (electron) and detachment (hole)
    densities of one state: eigenvectors of X^T X + Y^T Y among the virtual orbitals and of
    X X^T + Y Y^T among the occupied ones (unrelaxed difference density of TD-DFT / TDA / CIS,
    Head-Gordon 1995). The orbitals carrying ORBITALS_KEPT of each trace are kept."""
    attach, detach = [], []
    for spin, (occ, vir, x, y) in _amplitude_matrices(transitions, deexcitations).items():
        coefficients = np.asarray(mo_coefficients[min(spin, len(mo_coefficients) - 1)], dtype=float)
        for matrix, indexes, out in ((x.T @ x + y.T @ y, vir, attach), (x @ x.T + y @ y.T, occ, detach)):
            w, v = np.linalg.eigh(matrix)
            w = np.clip(w, 0.0, None)
            for k in _kept(w):
                if w[k] > 0:
                    out.append((float(w[k]), v[:, k] @ coefficients[indexes]))
    return attach, detach


def _orbitals_on_grid(data_model, rows, X, grid_step, nproc):
    """Orbitals given by AO coefficient rows, on the grid of the density differences."""
    rows = [np.asarray(r, dtype=float) for r in rows]
    if _use_qmckl():
        wf = qmckl_backend.Wavefunction(data_model, nproc=nproc)
        grids = wf.orbitals(np.array(rows), *wf.grid(grid_step))
    else:
        grids = []
        for k in range(0, len(rows), 2):
            pair = rows[k:k + 2] + rows[k:k + 1] * (2 - len(rows[k:k + 2]))
            g, *_ = nto_pair(data_model, pair[0], pair[1], grid_step=grid_step, nproc=nproc)
            grids.extend(g[:len(rows[k:k + 2])])
        grids = np.array(grids)
    if grids.shape[1:] != X.shape:
        raise ValueError("The orbitals and the density differences are not on the same grid")
    return grids


def difference_density(data_model, transitions, deexcitations, X, grid_step, nproc):
    """Unrelaxed density difference (excited minus ground state) of one state:
    attachment - detachment (attachment_detachment), or None without signed amplitudes.

    Why (27/11/2026, Thomas Cauchy): it was sum_j C_j^2 (phi_a^2 - phi_i^2), which leaves out
    the cross terms between configurations sharing an orbital. Against the exact density from
    all the amplitudes X and Y (Gaussian IOp(9/40=4), acetone and HCFClBr, 20 states), that
    diagonal sum differed by 20 to 51 % (relative L2 norm of the map) on the states with several
    configurations (HCFClBr S10, the bright state: 51 %; d_CT of acetone S5 100 pm instead of
    65), whereas the exact formula applied to the amplitudes printed by default (X above 0.1)
    stays within 15 % (d_CT 54 pm): the cross terms, not the missing amplitudes, made the error.
    For a single configuration both formulas are the same."""
    wavefunction = data_model.results.wavefunction
    attach, detach = attachment_detachment(transitions, deexcitations, wavefunction.MO_coefs)
    if not attach or not detach:
        return None
    grids = _orbitals_on_grid(data_model, [r for _, r in attach] + [r for _, r in detach], X, grid_step, nproc)
    weights = np.array([w for w, _ in attach] + [-w for w, _ in detach])
    return np.einsum("k,kxyz->xyz", weights, grids ** 2)


def transition_density(data_model, transitions, deexcitations, X, grid_step, nproc):
    """Transition density f sum_ia (X_ia + Y_ia) phi_i phi_a of one state on the grid of the
    density differences (see TD and transition_orbital_pairs); f from transition_density_factor;
    None without signed amplitudes (ORCA without TDA prints only the weights: cclib gives NaN)."""
    wavefunction = data_model.results.wavefunction
    pairs = transition_orbital_pairs(transitions, deexcitations, wavefunction.MO_coefs)
    if not pairs:
        return None
    grids = _orbitals_on_grid(data_model, [h for _, h, _ in pairs] + [e for _, _, e in pairs], X, grid_step, nproc)
    n = len(pairs)
    rho = np.einsum("k,kxyz->xyz", np.array([v for v, _, _ in pairs]), grids[:n] * grids[n:])
    return rho * transition_density_factor(transitions)


def transition_density_factor(transitions):
    """Factor of the transition density sum (X+Y) phi_i phi_a of a state: sqrt(2) for a
    restricted singlet (cclib amplitudes normalized to sum X^2 - Y^2 = 1 for the spatial
    excitation, shared by the alpha and beta spin orbitals), 1 with spin orbitals (unrestricted)."""
    spins = {sub[k][1] for sub in transitions for k in (0, 1)}
    return np.sqrt(2.0) if spins <= {0} else 1.0


def TD(data_model: LogData, transitions, grid_step=obk_step, nproc=4, verbose=False, deexcitations=None):
    """Density differences and charge-transfer descriptors of excited states.

    For each state, from its excitation amplitudes X (orbital i -> a) and de-excitation
    amplitudes Y: the unrelaxed electron density difference, attachment minus detachment
    (difference_density; the diagonal sum_j C_j^2 (phi_a^2 - phi_i^2) until 27/11/2026); the
    Tozer Lambda index sum k^2 <|phi_a| |phi_i|> / sum k^2 (k = X + Y, main pairs, see
    edd_amplitudes); the charge-transfer charge q_CT (integral of the
    positive part of the density difference), the distance d_CT between the barycentres of
    its positive and negative parts and the dipole mu_CT = q_CT d_CT (Le Bahers); and the
    transition density rho_T = f sum_ia (X_ia + Y_ia) phi_i phi_a (f: see
    transition_density_factor), whose first moment is the transition dipole:
    mu_0n = -integral r rho_T (electrons of charge -1), and |mu_0n|^2 gives the oscillator
    strength f = 2/3 Delta E |mu_0n|^2.

    Why (27/11/2026, Thomas Cauchy): until then the "overlap density" was
    sum_j C_j^2 phi_i phi_a, and an arrow joined the barycentres of its two signs. The squares
    lose the signs of the amplitudes, so that configurations that cancel (or add up) in the
    transition dipole were added; on HCFClBr (no symmetry) the arrow was 3 to 53 degrees away
    from the transition dipole printed by Gaussian (53 degrees for the bright state S10). With
    the signed, linear sum and all the amplitudes X and Y (Gaussian IOp(9/40=4)), the dipoles
    printed by Gaussian are found again within 1.4 degrees and 2 % on 20 states of acetone and
    HCFClBr (validation/calculs_20261127/tdip). With the amplitudes printed by default (X above
    0.1 only) the direction is within 3-38 degrees and the norm 2 to 8 times too large: the
    report therefore draws the dipole of the log and says when the density is approximate.

    Parameters
    ----------
    data_model : LogData
        Model whose orbitals the amplitudes refer to.
    transitions : list
        Excitation amplitudes X of the states (cclib etsecs without the de-excitations).
    grid_step : float, optional
    nproc : int, optional
    verbose : bool, optional
    deexcitations : list, optional
        De-excitation amplitudes Y of the states, (occupied, virtual, Y)
        (scanlog.split_deexcitations); none when the log does not print them.

    Returns
    -------
    out : list
        For each state, None when the log has no amplitudes for it, otherwise
        ``(EDD, Lambda, (d_CT [pm], q_CT [e], mu_CT [D], barycentre +, barycentre -),
        transition density rho_T, (transition dipole [e.bohr], centre))``; barycentres and
        centre (mean position weighted by |rho_T|) in bohr.
    X, Y, Z : numpy.ndarray or None
        Meshgrids of the points (bohr); None when no state has amplitudes.
    """

    ## To save time, the calculation is done in two phases:

    ## 1. Get all MOs involved in transitions and calculate them once
    if deexcitations is None or len(deexcitations) != len(transitions):
        deexcitations = [[] for _ in transitions]
    all_transitions = transitions
    transitions = [edd_amplitudes(t) for t in transitions]
    MO_list_alpha, MO_list_beta = _density_difference_MOs(transitions)
    # States without excitation amplitudes in the log give None (no EDD, Lambda, d_CT, q_CT)
    # (a pure beta excitation, as the emitting state of triplet O2, has no alpha orbital: the
    # former test on the alpha list alone gave it no EDD)
    if not MO_list_alpha and not MO_list_beta:
        return [None] * len(transitions), None, None, None
    MOs_alpha, MOs_beta = [], []
    if MO_list_alpha:
        MOs_alpha, X, Y, Z = MO(data_model, MO_list_alpha, spin="alpha", grid_step=grid_step, nproc=nproc)
    if MO_list_beta:
        MOs_beta, X, Y, Z = MO(data_model, MO_list_beta, spin="beta", grid_step=grid_step, nproc=nproc)
    
    dx, dy, dz = (X[10,0,0] - X[9,0,0]), (Y[0,10,0] - Y[0,9,0]), (Z[0,0,10] - Z[0,0,9])
    d3r = dx*dy*dz
    print("Element of volume :", d3r)

    ## 2. Combine MOs according to info in `et_transitions`
    out = []
    for i, T in enumerate(transitions):
        if len(all_transitions[i]) == 0:
            out.append(None)
            continue
        if i == 0:
            print("Calculating transitions...")
        # Density difference: exact unrelaxed formula from all the printed amplitudes
        vox_data = difference_density(data_model, all_transitions[i], deexcitations[i], X, grid_step, nproc)
        if vox_data is None:
            # no signed amplitude (ORCA without TDA prints only the weights)
            out.append(None)
            continue

        # Tozer Lambda (Peach 2008): sum k^2 O_ia / sum k^2, k = X + Y, O_ia = integral |phi_i| |phi_a|,
        # on the pairs of the main amplitudes (one orbital pair each, see edd_amplitudes)
        kappa = {}
        for start, end, c in T:
            kappa[(tuple(start), tuple(end))] = kappa.get((tuple(start), tuple(end)), 0.0) + c
        for start, end, c in deexcitations[i]:
            if (tuple(start), tuple(end)) in kappa:
                kappa[(tuple(start), tuple(end))] += c
        overlap, norm = 0.0, 0.0
        for (start, end), k in kappa.items():
            phi_i = (MOs_beta[MO_list_beta.index(start[0])] if start[1] == 1
                     else MOs_alpha[MO_list_alpha.index(start[0])])
            phi_a = (MOs_beta[MO_list_beta.index(end[0])] if end[1] == 1
                     else MOs_alpha[MO_list_alpha.index(end[0])])
            overlap += k * k * np.sum(np.abs(phi_i) * np.abs(phi_a)) * d3r
            norm += k * k
        tozer = overlap / norm if norm > 0 else None

        # Charge transfer (Le Bahers 2011): charge q_CT of the positive part, barycentres of the
        # two parts. No half-voxel shift: the grids give the values at the points X, Y, Z (the
        # former "+ dx/2" moved both barycentres by half a step).
        P_i, N_i = vox_data > 0.0, vox_data < 0.0
        DDp, DDn = vox_data[P_i], vox_data[N_i]
        Qctp, Qctn = np.sum(DDp)*d3r, np.sum(DDn)*d3r
        Pp = np.array([np.sum(DDp*G[P_i]) for G in (X, Y, Z)])*d3r/Qctp
        Pn = np.array([np.sum(DDn*G[N_i]) for G in (X, Y, Z)])*d3r/Qctn
        D = np.sqrt(np.sum(np.square(Pp - Pn)))       # bohr
        # Charge transfer dipole moment in Debye. D is in bohr (grid in bohr) and
        # units.ea0_to_D = 0.3934 is in fact D -> e.bohr, hence the division
        # (1 e.bohr = 2.5417 D).
        Mu = D*Qctp/ea0_to_D

        # Transition density: signed, linear sum over the orbital pairs of X + Y, all the
        # printed amplitudes
        rho_T = transition_density(data_model, all_transitions[i], deexcitations[i], X, grid_step, nproc)
        if rho_T is None:
            out += [(vox_data, tozer, (D*a0_to_pm, Qctp, Mu, Pp, Pn), None, None)]
            continue
        # Transition dipole (e.bohr): first moment of -rho_T (electrons)
        mu = -np.array([np.sum(rho_T * X), np.sum(rho_T * Y), np.sum(rho_T * Z)]) * d3r
        weight = np.abs(rho_T)
        total = np.sum(weight)
        centre = (np.array([np.sum(weight * X), np.sum(weight * Y), np.sum(weight * Z)]) / total
                  if total > 0 else np.zeros(3))

        out += [(vox_data, tozer, (D*a0_to_pm, Qctp, Mu, Pp, Pn), rho_T, (mu, centre))]

    return out, X, Y, Z



def Potential(data_model: LogData, grid_step=obk_step, nproc=4):
    """Electron density and molecular electrostatic potential (MEP) on the grid.

    The MEP is the potential of the nuclei (charges Z minus the ECP core electrons) minus
    the Coulomb potential of the electron density, computed by FFT convolution
    (_coulomb_convolution). The density is renormalized to the number of valence electrons.
    The core density of heavy atoms with an all-electron basis set is too narrow for the
    grid: the cores that the grid samples badly (_badly_sampled_cores) are integrated
    exactly on spheres and treated as point charges added to the nucleus, the density outside
    being renormalized. Checked against Gaussian's cubegen on the 0.002 isodensity surface
    (tests/data/mep_reference): root mean square difference below 0.002 a.u.

    Parameters
    ----------
    data_model : LogData
        Model with the basis set and the MO coefficients.
    grid_step : float, optional
        Step of the grid (bohr).
    nproc : int, optional

    Returns
    -------
    rho : numpy.ndarray
        Density renormalized to the valence electrons (e/bohr^3).
    MEP : numpy.ndarray
        Electrostatic potential (hartree/e).
    X, Y, Z : numpy.ndarray
        Meshgrids of the points (bohr).
    rho_raw : numpy.ndarray
        Density before renormalization (reused by the Fukui functions).
    """

    # With an effective core potential, the density holds only the valence electrons and the
    # nuclei are seen with the charge Z - core electrons (usual approximation, valid outside
    # the core region, i.e. on the iso-density surfaces where the MEP is drawn).
    charges = nuclear_charges(data_model)
    if _use_qmckl():
        wf = qmckl_backend.Wavefunction(data_model, nproc=nproc)
        X, Y, Z = wf.grid(grid_step)
        geo_spec = wf.geometry
    else:
        qc = json2orbkit.convert_data(data_model)
        X, Y, Z = _init_ORB_grid(qc, grid_step=grid_step)
        geo_spec = qc.geo_spec
    # Grid axes (regular grid from numpy.mgrid) and exact steps
    axes = [X[:, 0, 0], Y[0, :, 0], Z[0, 0, :]]
    steps = [a[1] - a[0] for a in axes]
    d3r = steps[0]*steps[1]*steps[2]

    rho_raw = wf.density(X, Y, Z) if _use_qmckl() else core.rho_compute(qc, numproc=nproc)

    # Renormalization of rho to account for discretization errors
    # (expected number of electrons). rho_raw is returned unchanged so that the
    # Fukui functions can reuse it (they are differences of raw densities).
    nb_e = valence_electrons(data_model)
    rho = (nb_e * rho_raw) / (np.sum(rho_raw)*d3r)

    # Cores that the regular grid samples badly (all-electron heavy atoms: about 1.4 of the
    # 28.6 electrons within 0.5 bohr of an iodine nucleus are missed at the default step).
    # Their charge is integrated exactly and seen from outside as a point charge on the
    # nucleus; only the density outside these spheres is renormalized. Without such cores
    # (light atoms, effective core potentials) the potential is computed as before.
    cores = _badly_sampled_cores(wf, axes, rho_raw, d3r) if _use_qmckl() else []
    rho_e = rho
    if cores:
        rho_e = rho_raw.copy()
        for _, _, box in cores:
            rho_e[box] = 0.0
        rho_e *= (nb_e - sum(q for _, q, _ in cores)) / (np.sum(rho_e)*d3r)
    point_charges = np.array(charges, dtype=float)
    for i, q, _ in cores:
        point_charges[i] -= q

    ## V_n, the contribution from nuclear charges (positive): sum_i Z_i/|r - R_i|,
    ## computed by broadcasting the three grid axes (no full 3D coordinate arrays).
    V_n = np.zeros(rho.shape)
    for i in range(len(geo_spec)):
        R = np.sqrt((axes[0][:, None, None] - geo_spec[i][0])**2
                    + (axes[1][None, :, None] - geo_spec[i][1])**2
                    + (axes[2][None, None, :] - geo_spec[i][2])**2)
        R[R < 0.0005] = np.inf
        V_n += point_charges[i]/R
    del R

    ## V_e, the contribution from the electron density (negative):
    ## V_e(r_k) = d3r * (rho_k + sum_{j != k} rho_j / |r_k - r_j|), i.e. the
    ## convolution of rho with the kernel 1/|d| (0 at d = 0) on the displacements
    ## d = (i*dx, j*dy, l*dz), |i| < n_x... The kernel uses the exact grid steps.
    V_e = rho_e + _coulomb_convolution(rho_e, steps, nproc)
    V_e *= d3r
    MEP = V_n - V_e

    return rho, MEP, X, Y, Z, rho_raw


## Core spheres of the MEP (radii in bohr, at most CORE_NEIGHBOUR_FRACTION x the distance to the
## nearest atom). A core is treated apart when the grid misses more than CORE_CHARGE_TOLERANCE
## electrons within CORE_TEST_RADIUS of the nucleus (steps 0.075-0.1: H, C, N, O < 0.02;
## all-electron Cl 0.09-0.37, Br 0.5-0.7, I 1.4-3.4); its charge is then integrated within
## CORE_RADIUS. Against Gaussian's cubegen potential on the 0.002 surface (RMS, a.u., steps
## 0.075 / 0.1): CH3Cl 0.0031 / 0.013 -> 0.0004 / 0.0008, CH3Br 0.0098 / 0.017 -> 0.0004 /
## 0.0003, CH3I 0.019 / 0.042 -> 0.0006 / 0.0008 (tests/data/mep_reference, test_mep_against_gaussian).
CORE_TEST_RADIUS = 0.5
CORE_RADIUS = 1.0
CORE_NEIGHBOUR_FRACTION = 0.4
CORE_CHARGE_TOLERANCE = 0.05


def _sphere_charge(wf, center, radius, n_radial=60, lebedev_order=35):
    """Electrons within `radius` of `center`: Gauss-Legendre on u with r = radius u^3 (points
    gathered near the nucleus, where the density has its cusp) times a Lebedev sphere."""
    from scipy.integrate import lebedev_rule
    directions, w_ang = lebedev_rule(lebedev_order)          # (3, n), weights summing to 4 pi
    u, w_u = np.polynomial.legendre.leggauss(n_radial)
    u = (u + 1)/2
    r = radius*u**3
    w_r = r**2 * radius*3*u**2 * w_u/2                       # r^2 dr/du du
    points = center[None, None, :] + r[:, None, None]*directions.T[None, :, :]
    rho = wf.density(points[..., 0], points[..., 1], points[..., 2])
    return float(np.sum(rho * w_r[:, None] * w_ang[None, :]))


def _grid_ball(axes, center, radius):
    """(index of the small box around the sphere, boolean mask of the sphere in that box)."""
    ranges = [np.flatnonzero(np.abs(a - c) < radius) for a, c in zip(axes, center)]
    inside = ((axes[0][ranges[0]][:, None, None] - center[0])**2
              + (axes[1][ranges[1]][None, :, None] - center[1])**2
              + (axes[2][ranges[2]][None, None, :] - center[2])**2) < radius**2
    return np.ix_(*ranges), inside


def _badly_sampled_cores(wf, axes, rho_raw, d3r):
    """[(atom index, exact charge within its core sphere, grid mask of the sphere), ...] for
    the atoms whose core density the grid misses by more than CORE_CHARGE_TOLERANCE."""
    geo = np.asarray(wf.geometry, dtype=float)
    distances = np.linalg.norm(geo[:, None] - geo[None], axis=-1) + np.eye(len(geo))*1e9
    limit = CORE_NEIGHBOUR_FRACTION*distances.min(axis=1)
    cores = []
    for i, center in enumerate(geo):
        test_radius = min(CORE_TEST_RADIUS, limit[i])
        box, inside = _grid_ball(axes, center, test_radius)
        on_grid = np.sum(rho_raw[box][inside])*d3r
        if abs(on_grid - _sphere_charge(wf, center, test_radius)) <= CORE_CHARGE_TOLERANCE:
            continue
        radius = min(CORE_RADIUS, limit[i])
        box, inside = _grid_ball(axes, center, radius)
        mask = np.zeros(rho_raw.shape, dtype=bool)
        mask[box] = inside
        cores.append((i, _sphere_charge(wf, center, radius), mask))
    return cores


def _coulomb_convolution(rho, steps, nproc=None):
    """sum_{j != k} rho_j / |r_k - r_j| on a regular grid, by FFT.

    The kernel covers the displacements -(n-1)..(n-1) along each axis. The
    linear convolution is obtained with a circular one of length L >= 2n-1:
    for the output points m = n-1+k (k = 0..n-1) the kernel indices m-j stay in
    [0, 2n-2], so nothing wraps around. This needs (2n)^3 instead of (3n)^3 points."""
    from scipy import fft
    shape = rho.shape
    kernel_shape = [2*n - 1 for n in shape]
    fft_shape = [fft.next_fast_len(k, real=True) for k in kernel_shape]
    disp = [np.arange(1 - n, n) * h for n, h in zip(shape, steps)]
    kernel = (disp[0][:, None, None]**2 + disp[1][None, :, None]**2
              + disp[2][None, None, :]**2)
    kernel[tuple(n - 1 for n in shape)] = np.inf
    np.sqrt(kernel, out=kernel)
    np.divide(1.0, kernel, out=kernel)
    workers = nproc or 1
    spectrum = fft.rfftn(kernel, s=fft_shape, workers=workers)
    del kernel
    spectrum *= fft.rfftn(rho, s=fft_shape, workers=workers)
    full = fft.irfftn(spectrum, s=fft_shape, workers=workers)
    del spectrum
    return np.ascontiguousarray(full[tuple(slice(n - 1, 2*n - 1) for n in shape)])

def Fukui(data_model_opt: LogData, data_model_sp: LogData, precomputed_rho_opt=None, label=None, grid_step=obk_step, nproc=4):
    """Fukui function: density difference between the reference and a single point with one
    electron more or less, at the same geometry.

    The difference is taken so that it is the added electron density: rho(N+1) - rho(N)
    when the single point has one more electron (f+), rho(N) - rho(N-1) when it has one
    less (f-).

    Parameters
    ----------
    data_model_opt : LogData
        Reference (N electrons).
    data_model_sp : LogData
        Single point with N+1 or N-1 electrons, at the same geometry.
    precomputed_rho_opt : numpy.ndarray, optional
        Density of the reference on the same grid (from Potential), to avoid computing it
        again.
    label : str, optional
        Unused.
    grid_step : float, optional
    nproc : int, optional

    Returns
    -------
    delta_rho : numpy.ndarray
        Fukui function on the grid.
    X, Y, Z : numpy.ndarray
    rho_opt : numpy.ndarray
        Density of the reference (to reuse for the other single point).

    Raises
    ------
    ValueError
        The two calculations have the same charge.
    """

    if _use_qmckl():
        wf_opt = qmckl_backend.Wavefunction(data_model_opt, nproc=nproc)
        wf_sp = qmckl_backend.Wavefunction(data_model_sp, nproc=nproc)
        X, Y, Z = wf_opt.grid(grid_step)
        density_opt = lambda: wf_opt.density(X, Y, Z)
        density_sp = lambda: wf_sp.density(X, Y, Z)
    else:
        qc_opt = json2orbkit.convert_data(data_model_opt) # déjà fait si MEP ! 
        qc_sp = json2orbkit.convert_data(data_model_sp) # même chose que rho ref mais avec autre état. 
        X, Y, Z = _init_ORB_grid(qc_opt, grid_step=grid_step) # vérifier que l'on a la même ! 
        density_opt = lambda: core.rho_compute(qc_opt, numproc=nproc)
        density_sp = lambda: core.rho_compute(qc_sp, numproc=nproc)

    dx, dy, dz = (X[10,0,0] - X[9,0,0]), (Y[0,10,0] - Y[0,9,0]), (Z[0,0,10] - Z[0,0,9])
    d3r = dx*dy*dz

    # Reuse rho_opt only if it is a raw density array on this very grid
    # (anything else, e.g. False after a failed MEP, would silently give f = rho_sp).
    if isinstance(precomputed_rho_opt, np.ndarray) and precomputed_rho_opt.shape == X.shape:
      rho_opt = precomputed_rho_opt
    else:
      if precomputed_rho_opt is not None:
        print("Warning: precomputed reference density ignored (not an array on the Fukui grid)")
      rho_opt = density_opt()
    
    rho_sp = density_sp()
    
    charge_diff = data_model_opt.molecule.charge - data_model_sp.molecule.charge
    print ("OPT and SP charges and diff", data_model_opt.molecule.charge , data_model_sp.molecule.charge, charge_diff )
    ## Calculation of the delta rho  
    ## For f+ we should have density of anion - density of ground state (charge_diff = 0 --1)
    ## For f- we should have density of ground state - density of cation (charge_diff = 0 -+1)   
    if charge_diff > 0 :
        delta_rho = np.subtract(rho_sp, rho_opt)
    elif  charge_diff < 0 :
        delta_rho = np.subtract(rho_opt, rho_sp)


    else:
        raise ValueError("Fukui function requested for two calculations with the same charge")

    print("Rho : ", np.sum(rho_opt)*d3r, "(", np.min(rho_opt)," ... ", np.max(rho_opt),")")
    print("d : ", dx, dy, dz)
    print("P0 : ", X[0,0,0], Y[0,0,0], Z[0,0,0])
    print("P1 : ", X[-1,0,0], Y[0,-1,0], Z[0,0,-1])

    return delta_rho, X, Y, Z, rho_opt


def Fdual(data_model_opt: LogData, delta_rho_plus, delta_rho_minus, grid_step=obk_step):

    """Dual descriptor f+ - f- on the grid of the reference.

    Parameters
    ----------
    data_model_opt : LogData
        Reference (for the grid).
    delta_rho_plus, delta_rho_minus : numpy.ndarray
        Fukui functions f+ and f- (Fukui).
    grid_step : float, optional

    Returns
    -------
    dual : numpy.ndarray
    X, Y, Z : numpy.ndarray
    """
    if _use_qmckl():
        X, Y, Z = qmckl_backend.Wavefunction(data_model_opt).grid(grid_step)
    else:
        qc_opt = json2orbkit.convert_data(data_model_opt)
        X, Y, Z = _init_ORB_grid(qc_opt, grid_step=grid_step)

    dx, dy, dz = (X[10,0,0] - X[9,0,0]), (Y[0,10,0] - Y[0,9,0]), (Z[0,0,10] - Z[0,0,9])
    d3r = dx*dy*dz

    #rho_opt = core.rho_compute(qc_opt, numproc=4)
    #rho_spplus = core.rho_compute(qc_spplus, numproc=4)
    #rho_spminus = core.rho_compute(qc_spminus, numproc=4)

    #delta_rho_plus = np.subtract(rho_spplus, rho_opt)
    #delta_rho_minus = np.subtract(rho_opt, rho_spminus)
    delta_rho_2 =  np.subtract(delta_rho_plus, delta_rho_minus)

    #print("Rho : ", np.sum(rho_opt)*d3r, "(", np.min(rho_opt)," ... ", np.max(rho_opt),")")
    #print("d : ", dx, dy, dz)
    #print("P0 : ", X[0,0,0], Y[0,0,0], Z[0,0,0])
    #print("P1 : ", X[-1,0,0], Y[0,-1,0], Z[0,0,-1])

    return delta_rho_2, X, Y, Z


def CDFT_plus_Indices(data_model_opt: LogData, data_model_spplus: LogData):
    """Electron affinity and condensed f+ from the single point with one more electron.

    Parameters
    ----------
    data_model_opt : LogData
        Reference (N electrons).
    data_model_spplus : LogData
        Single point with N+1 electrons.

    Returns
    -------
    A : float or None
        Electron affinity E(N) - E(N+1), in eV.
    fplus_mulliken, fplus_hirshfeld : numpy.ndarray or None
        Condensed f+ per atom: charge(N) - charge(N+1) (Hirshfeld: empty unless both logs have them).
        All None when the energies or the Mulliken charges are missing.
    """
    Eref = data_model_opt.results.wavefunction.total_molecular_energy
    Eplus = data_model_spplus.results.wavefunction.total_molecular_energy
    Mulliken_partial_charges_opt = data_model_opt.results.wavefunction.Mulliken_partial_charges
    Mulliken_partial_charges_spplus = data_model_spplus.results.wavefunction.Mulliken_partial_charges
    Hirshfeld_partial_charges_opt = data_model_opt.results.wavefunction.Hirshfeld_partial_charges
    Hirshfeld_partial_charges_spplus = data_model_spplus.results.wavefunction.Hirshfeld_partial_charges

    # Check if all necessary data is available
    if (
      Eref is None
      or Eplus is None
      or Mulliken_partial_charges_opt is None
      or Mulliken_partial_charges_spplus is None
    ):
      return None, None, None

    # total_molecular_energy is in hartree (scanlog converts the cclib eV values); A in eV
    A = (Eref-Eplus) * Eh_to_eV

    OPT_charges = np.array(Mulliken_partial_charges_opt)
    SPplus_charges = np.array(Mulliken_partial_charges_spplus)
    fplus_lambda_mulliken = np.subtract(OPT_charges, SPplus_charges)

    # A condensed Fukui function is a difference of the charges of two logs: with Hirshfeld
    # charges in only one of them (pop=hirshfeld forgotten in the ion single point) it cannot be
    # computed and is left empty, as when no log prints them. Before 28/11/2026 the empty list
    # was subtracted from the array and the report stopped (review finding 1.4).
    if Hirshfeld_partial_charges_opt is not None and Hirshfeld_partial_charges_spplus is not None:
      fplus_lambda_hirshfeld = np.subtract(np.array(Hirshfeld_partial_charges_opt),
                                           np.array(Hirshfeld_partial_charges_spplus))
    else:
      fplus_lambda_hirshfeld = np.array([])

    return A, fplus_lambda_mulliken, fplus_lambda_hirshfeld
    #return A, fplus_lambda_mulliken


def CDFT_minus_Indices(data_model_opt: LogData, data_model_spminus: LogData):
    """Ionization potential and condensed f- from the single point with one electron less.

    Parameters
    ----------
    data_model_opt : LogData
        Reference (N electrons).
    data_model_spminus : LogData
        Single point with N-1 electrons.

    Returns
    -------
    I : float or None
        Ionization potential E(N-1) - E(N), in eV.
    fminus_mulliken, fminus_hirshfeld : numpy.ndarray or None
        Condensed f- per atom: charge(N-1) - charge(N) (Hirshfeld: empty unless both logs have them).
    """
    Eref = data_model_opt.results.wavefunction.total_molecular_energy
    Eminus = data_model_spminus.results.wavefunction.total_molecular_energy
    Mulliken_partial_charges_opt = data_model_opt.results.wavefunction.Mulliken_partial_charges
    Mulliken_partial_charges_spminus = data_model_spminus.results.wavefunction.Mulliken_partial_charges
    Hirshfeld_partial_charges_opt = data_model_opt.results.wavefunction.Hirshfeld_partial_charges
    Hirshfeld_partial_charges_spminus = data_model_spminus.results.wavefunction.Hirshfeld_partial_charges
    
    # Skip if missing data
    if (
      Eref is None
      or Eminus is None
      or Mulliken_partial_charges_opt is None
      or Mulliken_partial_charges_spminus is None
    ):
      return None, None, None

    # total_molecular_energy is in hartree (scanlog converts the cclib eV values); I in eV
    I = (Eminus-Eref) * Eh_to_eV

    OPT_charges = np.array(Mulliken_partial_charges_opt)
    SPminus_charges = np.array(Mulliken_partial_charges_spminus)
    fminus_lambda_mulliken = np.subtract(SPminus_charges, OPT_charges)

    # Both logs needed, as for f+ in CDFT_plus_Indices
    if Hirshfeld_partial_charges_opt is not None and Hirshfeld_partial_charges_spminus is not None:
      fminus_lambda_hirshfeld = np.subtract(np.array(Hirshfeld_partial_charges_spminus),
                                            np.array(Hirshfeld_partial_charges_opt))
    else:
      fminus_lambda_hirshfeld = np.array([])

    return I, fminus_lambda_mulliken, fminus_lambda_hirshfeld
    #return I, fminus_lambda_mulliken

def CDFT_Indices(data_model_opt: LogData, data_model_spplus: LogData, data_model_spminus: LogData):

    """Conceptual DFT global indices and condensed Fukui functions (finite differences).

    A and I come from the single points with one more and one less electron; when both
    exist: electronegativity Khi = (I + A)/2, hardness Eta = I - A, electrophilicity
    Omega = Khi^2 / (2 Eta), electron flow DeltaN = Khi / Eta (eV), and the condensed dual
    descriptor f+ - f-.

    Parameters
    ----------
    data_model_opt : LogData or None
        Reference.
    data_model_spplus, data_model_spminus : LogData or None
        Single points with N+1 and N-1 electrons.

    Returns
    -------
    tuple
        A, I, Khi, Eta, Omega, DeltaN, then the condensed f+, f-, dual descriptor with
        Mulliken charges, then with Hirshfeld charges; None for what cannot be computed.
    """

    if data_model_opt is None:
      return None, None, None, None, None, None, None, None, None, None, None, None

    # Compute the CDFT Plus Indices
    A = None
    fplus_lambda_mulliken = None
    fplus_lambda_hirshfeld = None
    if data_model_spplus is not None:
      A, fplus_lambda_mulliken, fplus_lambda_hirshfeld = CDFT_plus_Indices(data_model_opt, data_model_spplus)
    
    # Compute the CDFT Minus Indices
    I = None
    fminus_lambda_mulliken = None
    fminus_lambda_hirshfeld = None
    if data_model_spminus is not None:
      I, fminus_lambda_mulliken, fminus_lambda_hirshfeld = CDFT_minus_Indices(data_model_opt, data_model_spminus)
    
    
    #A, fplus_lambda_mulliken = CDFT_plus_Indices(j_data_opt, j_data_spplus)
    #I, fminus_lambda_mulliken = CDFT_minus_Indices(j_data_opt, j_data_spminus)


    has_dual = (
      # CDFT Plus Indices available
      (
        A is not None
        and fplus_lambda_mulliken is not None
        and fplus_lambda_hirshfeld is not None
      )
      # CDFT Minus Indices available
      and (
        I is not None
        and fminus_lambda_mulliken is not None
        and fminus_lambda_hirshfeld is not None
      )
    )
    
    Khi = None
    Eta = None
    Omega = None
    DeltaN = None
    fdual_lambda_mulliken = None
    fdual_lambda_hirshfeld = None
    
    if has_dual:
      Khi = (I+A)/2.
      Eta = I-A
      Omega = Khi*Khi/(2*Eta)
      DeltaN = Khi/Eta

      ## Calculations for the condensed fukui and condensed dual descriptor based on Mulliken and Hirshfeld charges 
      fdual_lambda_mulliken = np.subtract(fplus_lambda_mulliken, fminus_lambda_mulliken)
      # f+ - f-: empty when one of them could not be computed (Hirshfeld charges missing in a log)
      if len(fplus_lambda_hirshfeld) and len(fminus_lambda_hirshfeld):
        fdual_lambda_hirshfeld = np.subtract(fplus_lambda_hirshfeld, fminus_lambda_hirshfeld)
      else:
        fdual_lambda_hirshfeld = np.array([])

    #c_Omega_plus_mulliken = np.multiply(Omega, fplus_lambda_mulliken)
    #c_Omega_minus_mulliken = np.multiply(Omega, fminus_lambda_mulliken)
    #c_Omega_dual_mulliken = np.multiply(Omega, fdual_lambda_mulliken)

    #c_Omega_plus_hirshfeld = np.multiply(Omega, fplus_lambda_hirshfeld)
    #c_Omega_minus_hirshfeld = np.multiply(Omega, fminus_lambda_hirshfeld)
    #c_Omega_dual_hirshfeld = np.multiply(Omega, fdual_lambda_hirshfeld)

    #return A, I, Khi, Eta, Omega, DeltaN, fplus_lambda_mulliken, fminus_lambda_mulliken, fdual_lambda_mulliken, fplus_lambda_hirshfeld, fminus_lambda_hirshfeld, fdual_lambda_hirshfeld, c_Omega_plus_mulliken, c_Omega_minus_mulliken, c_Omega_dual_mulliken, c_Omega_plus_hirshfeld, c_Omega_minus_hirshfeld, c_Omega_dual_hirshfeld

    return A, I, Khi, Eta, Omega, DeltaN, fplus_lambda_mulliken, fminus_lambda_mulliken, fdual_lambda_mulliken, fplus_lambda_hirshfeld, fminus_lambda_hirshfeld, fdual_lambda_hirshfeld
