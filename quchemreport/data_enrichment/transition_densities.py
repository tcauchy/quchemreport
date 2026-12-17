"""Grid computations of the excited states: electron density differences (attachment minus
detachment), transition densities and their amplitudes (TD).

Moved from orbitals_on_grid.py, unchanged (step 8 of the review, 04/12/2026).
"""

import numpy as np
from quchemreport.utility_services.units import EBOHR_PER_DEBYE, PM_PER_BOHR
from quchemreport.utility_services.parameters import GRID_STEP
from quchemreport.utility_services.log_data import LogData
from quchemreport.utility_services.computed_data import ExcitedStateDensities
from quchemreport.data_enrichment import isovalues, qmckl_backend
from quchemreport.utility_services import messages


# Share of sum k^2 kept for the Lambda index: the largest k^2 first, the pairs left out change
# Lambda by at most 1e-5 of it (0 <= O_ia <= 1), and bound the number of orbitals on the grid for
# a log printed with every amplitude (push-pull H2N-(CH=CH)6-NO2, 10 states: 242 orbitals instead
# of all; 08/12/2026, studies/2026-11-28-review/point_formulas).
LAMBDA_WEIGHT_KEPT = 1.0 - 1.0e-5


def density_centre(rho_T, X, Y, Z, geometry):
    """Centre (bohr) of a transition density: the mean position weighted by |rho_T|, the point the
    transition dipole is drawn through (visualization_engine.excited_states.viz_transition_dipole);
    for a zero transition density (isovalues.zero_field), the centroid of the atoms (geometry: one
    row of coordinates per atom, bohr).

    Why the centroid for a zero density (Thomas Cauchy, 10/12/2026,
    studies/2026-12-06-audits/point_debian13/PLAN_TDIP.md): |rho_T| is then rounding noise and so was
    its weighted centre. O2, Gaussian 09, T3 (3Sigma_u+, zero by symmetry, |rho_T| <= 7e-17): the
    forbidden-transition sphere was drawn 0.156 bohr off the bond middle along the bond, a point
    that D_inf_h symmetry forbids, and at a different place on another machine (cluster
    (-6.6e-4, -6.6e-4, 0.1556) bohr, Debian 13 office computer (4.4e-4, 4.4e-4, 0.1526) bohr); the
    camera, which frames the sphere, moved the whole picture with it. The centroid is fixed by
    every operation of the point group (where symmetry puts the centre of any density) and does
    not depend on the grid. Rejected: the centre of the bounding box of the atoms (depends on the
    orientation of the axes), the centre of nuclear charge (a weighting with no meaning for a
    density that does not exist), no sphere (the picture would no longer show "forbidden").
    The same test of "zero" as the picture without surface (isovalues.isovalue), here on the full
    grid, there on the grid of the picture: for a field zero by symmetry both see rounding noise.
    """
    weight = np.abs(rho_T)
    total = np.sum(weight)
    if isovalues.zero_field(rho_T) or not total > 0:
        return np.mean(np.asarray(geometry, dtype=float).reshape((-1, 3)), axis=0)
    return np.array([np.sum(weight * X), np.sum(weight * Y), np.sum(weight * Z)]) / total


def lambda_pairs(transitions, deexcitations):
    """Pairs ((i, spin), (a, spin)) -> k = X + Y of one state for the Lambda index: every printed
    pair (X, and Y on the same orbitals when the log prints de-excitations; TDA: k = X), the
    largest k^2 first until LAMBDA_WEIGHT_KEPT of their sum. Empty without a finite amplitude."""
    kappa = {}
    for amplitudes in (transitions, deexcitations or []):
        for start, end, c in amplitudes:
            if np.isfinite(c):
                key = (tuple(start), tuple(end))
                kappa[key] = kappa.get(key, 0.0) + float(c)
    order = sorted(kappa.items(), key=lambda item: -item[1] * item[1])
    total = sum(k * k for _, k in order)
    kept, weight = {}, 0.0
    for key, k in order:
        if kept and weight >= LAMBDA_WEIGHT_KEPT * total:
            break
        kept[key] = k
        weight += k * k
    return kept


def lambda_indices(data_model, transitions, deexcitations, X, Y, Z, d3r, nproc):
    """Lambda index of each state (Peach, Benfield, Helgaker, Tozer, J. Chem. Phys. 2008, 128,
    044118, doi:10.1063/1.2831900, eqs. 2-4): sum_ia k_ia^2 O_ia / sum_ia k_ia^2, k = X + Y,
    O_ia = integral |phi_i| |phi_a|, over the printed pairs (lambda_pairs); None for a state
    without a finite amplitude.

    Why (Thomas Cauchy, 08/12/2026): until then Lambda was summed over the main pairs only
    (|X| >= 0.1 with cclib's normalization), because each pair needed its two orbitals stored on
    the grid (more than 10 minutes and 6 GB for 10 states of HCFClBr printed with all the
    amplitudes, 27/11/2026). Against the sum over all the pairs of the paper, measured on 100
    states of 11 logs printed with every amplitude: median difference 0.001, at most 0.032
    (acetone S5, Gaussian: 0.772 instead of 0.740). The overlaps O_ia are now accumulated
    point chunk by point chunk (qmckl_backend.Wavefunction.abs_products), so every printed pair
    can be used: the definition of the paper, with the amplitudes available (X only for TDA or
    when the log prints no de-excitation)."""
    pairs = [lambda_pairs(t, d) for t, d in zip(transitions, deexcitations)]
    wf = qmckl_backend.Wavefunction(data_model, nproc=nproc)
    overlaps = {}
    for spin in sorted({key[0][1] for p in pairs for key in p}):
        occupied = sorted({key[0][0] for p in pairs for key in p if key[0][1] == spin})
        virtual = sorted({key[1][0] for p in pairs for key in p if key[0][1] == spin})
        coefficients = wf.coefficients[min(spin, len(wf.coefficients) - 1)]
        matrix = wf.abs_products(coefficients[occupied], coefficients[virtual], X, Y, Z) * d3r
        overlaps[spin] = ({i: n for n, i in enumerate(occupied)}, {a: n for n, a in enumerate(virtual)}, matrix)
    indices = []
    for p in pairs:
        norm = sum(k * k for k in p.values())
        if norm <= 0:
            indices.append(None)
            continue
        total = 0.0
        for ((i, spin), (a, _)), k in p.items():
            rows, columns, matrix = overlaps[spin]
            total += k * k * matrix[rows[i], columns[a]]
        indices.append(total / norm)
    return indices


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
    of the printed amplitudes (about 100 for HCFClBr with IOp(9/40=4)).

    References
    ----------
    .. [1] F. Plasser, M. Wormit, A. Dreuw, J. Chem. Phys. 2014, 141, 024106, doi:10.1063/1.4885819,
       eq. 53 (NTO: singular value decomposition of the transition density matrix, checked 08/12/2026).
    .. [2] R. L. Martin, J. Chem. Phys. 2003, 118, 4775, doi:10.1063/1.1558471 (CIS/TDA).
    """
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
    Head-Gordon 1995). The orbitals carrying ORBITALS_KEPT of each trace are kept.

    References
    ----------
    .. [1] M. Head-Gordon, A. M. Grana, D. Maurice, C. A. White, J. Phys. Chem. 1995, 99, 14261,
       doi:10.1021/j100039a012 (CIS: oo and vv blocks of the difference density, eq. 13).
    .. [2] F. Furche, R. Ahlrichs, J. Chem. Phys. 2002, 117, 7433, doi:10.1063/1.1508368, eq. 19
       (unrelaxed difference density of TD-DFT with X and Y; erratum doi:10.1063/1.1824903 concerns W
       only). Both checked against the code on 08/12/2026.
    """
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


def _sum_on_grid(data_model, weights, left, right, X, grid_step, nproc):
    """sum_k weights[k] left[k] right[k] (right None: left[k]^2) of orbitals given by AO coefficient rows, on the
    grid of the density differences (qmckl_backend.Wavefunction.weighted_products)."""
    wf = qmckl_backend.Wavefunction(data_model, nproc=nproc)
    density = wf.weighted_products(weights, np.array(left), None if right is None else np.array(right), *wf.grid(grid_step))
    if density.shape != X.shape:
        raise ValueError("The orbitals and the density differences are not on the same grid")
    return density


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
    return _sum_on_grid(data_model, [w for w, _ in attach] + [-w for w, _ in detach],
                        [r for _, r in attach] + [r for _, r in detach], None, X, grid_step, nproc)


def transition_density(data_model, transitions, deexcitations, X, grid_step, nproc):
    """Transition density f sum_ia (X_ia + Y_ia) phi_i phi_a of one state on the grid of the
    density differences (see TD and transition_orbital_pairs); f from transition_density_factor;
    None without signed amplitudes (ORCA without TDA prints only the weights: cclib gives NaN)."""
    wavefunction = data_model.results.wavefunction
    pairs = transition_orbital_pairs(transitions, deexcitations, wavefunction.MO_coefs)
    if not pairs:
        return None
    rho = _sum_on_grid(data_model, [v for v, _, _ in pairs], [h for _, h, _ in pairs], [e for _, _, e in pairs], X,
                       grid_step, nproc)
    return rho * transition_density_factor(transitions)


def transition_density_factor(transitions):
    """Factor of the transition density sum (X+Y) phi_i phi_a of a state: sqrt(2) for a
    restricted singlet (cclib amplitudes normalized to sum X^2 - Y^2 = 1 for the spatial
    excitation, shared by the alpha and beta spin orbitals), 1 with spin orbitals (unrestricted)."""
    spins = {sub[k][1] for sub in transitions for k in (0, 1)}
    return np.sqrt(2.0) if spins <= {0} else 1.0


def ES_densities(data_model: LogData, transitions, grid_step=GRID_STEP, nproc=4, deexcitations=None, indices=None):
    """Density differences and charge-transfer descriptors of excited states.

    For each state, from its excitation amplitudes X (orbital i -> a) and de-excitation
    amplitudes Y: the unrelaxed electron density difference, attachment minus detachment
    (difference_density; the diagonal sum_j C_j^2 (phi_a^2 - phi_i^2) until 27/11/2026); the
    Lambda index sum k^2 <|phi_a| |phi_i|> / sum k^2 (k = X + Y, every printed pair, see
    lambda_indices; the main pairs only until 08/12/2026); the charge-transfer charge q_CT (integral of the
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
    HCFClBr (studies/2026-11-27-calibrations/transition_dipole). With the amplitudes printed by default (X above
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
    deexcitations : list, optional
        De-excitation amplitudes Y of the states, (occupied, virtual, Y)
        (scanlog.split_deexcitations); none when the log does not print them.
    indices : iterable of int, optional
        States to compute (0-based); the others give None. Default: every state.

    Why indices (audit finding F-ENG-2, 14/12/2026): every state got its two full grids (density
    difference, transition density) and its Lambda, and only the selected states were read
    (excited_states.compute_ES_transitions_and_EDD, the pictures, the table, the JSON export). In the
    snapshots camphor_g09 kept the grids of 10 states for 3 selected; each state holds two grids of
    277 MiB for [6]helicene, whose report peaked at 40.8 GiB (studies/2026-12-06-audits/point_memory).
    The values of a state do not depend on the other states (lambda_indices sums pair by pair), so
    computing the selected ones only changes nothing in the report.

    Returns
    -------
    out : list
        For each state, None when the log has no amplitudes for it, otherwise an
        ExcitedStateDensities (utility_services.computed_data: density difference, Lambda, d_CT in
        pm, q_CT, mu_CT, barycentres, transition density, transition dipole, centre; a positional
        tuple until 08/12/2026).
    X, Y, Z : numpy.ndarray or None
        Meshgrids of the points (bohr); None when no state has amplitudes.

    References
    ----------
    .. [1] T. Le Bahers, C. Adamo, I. Ciofini, J. Chem. Theory Comput. 2011, 7, 2498,
       doi:10.1021/ct200308m, eqs. 2-7 (q_CT, barycentres, d_CT, mu_CT; checked 08/12/2026).
    .. [2] M. J. G. Peach, P. Benfield, T. Helgaker, D. J. Tozer, J. Chem. Phys. 2008, 128, 044118,
       doi:10.1063/1.2831900, eqs. 2-4 (Lambda, lambda_indices).
    .. [3] F. Maschietto et al., J. Comput. Chem. 2018, 39, 735, doi:10.1002/jcc.25144 (unrelaxed and
       relaxed d_CT agree up to about 4-5 Angstrom only).
    """

    if deexcitations is None or len(deexcitations) != len(transitions):
        deexcitations = [[] for _ in transitions]
    # The states not asked for are computed as states without amplitudes: None, and their orbitals are
    # not put on the grid by lambda_indices (F-ENG-2, see above)
    if indices is not None:
        wanted = {int(k) for k in indices}
        transitions = [t if k in wanted else [] for k, t in enumerate(transitions)]
        deexcitations = [d if k in wanted else [] for k, d in enumerate(deexcitations)]
    # States without a finite amplitude in the log give None (no EDD, Lambda, d_CT, q_CT)
    if not any(lambda_pairs(t, d) for t, d in zip(transitions, deexcitations)):
        return [None] * len(transitions), None, None, None
    wavefunction = qmckl_backend.Wavefunction(data_model, nproc=nproc)
    X, Y, Z = wavefunction.grid(grid_step)
    dx, dy, dz = (X[10,0,0] - X[9,0,0]), (Y[0,10,0] - Y[0,9,0]), (Z[0,0,10] - Z[0,0,9])
    d3r = dx*dy*dz
    messages.debug("Element of volume :", d3r)
    lambdas = lambda_indices(data_model, transitions, deexcitations, X, Y, Z, d3r, nproc)
    all_transitions = transitions

    out = []
    messages.info("Calculating transitions...")
    for i in range(len(transitions)):
        if len(all_transitions[i]) == 0:
            out.append(None)
            continue
        # Density difference: exact unrelaxed formula from all the printed amplitudes
        vox_data = difference_density(data_model, all_transitions[i], deexcitations[i], X, grid_step, nproc)
        if vox_data is None:
            # no signed amplitude (ORCA without TDA prints only the weights)
            out.append(None)
            continue

        # Lambda index (Peach 2008) over the printed pairs, see lambda_indices
        tozer = lambdas[i]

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
        # D (bohr) * Qctp (e) is in e.bohr; EBOHR_PER_DEBYE (0.3934) e.bohr make one Debye
        # (1 e.bohr = 2.5417 D).
        Mu = D*Qctp/EBOHR_PER_DEBYE

        # Transition density: signed, linear sum over the orbital pairs of X + Y, all the
        # printed amplitudes
        rho_T = transition_density(data_model, all_transitions[i], deexcitations[i], X, grid_step, nproc)
        if rho_T is None:
            out.append(ExcitedStateDensities(vox_data, tozer, D*PM_PER_BOHR, Qctp, Mu, Pp, Pn))
            continue
        # Transition dipole (e.bohr): first moment of -rho_T (electrons)
        mu = -np.array([np.sum(rho_T * X), np.sum(rho_T * Y), np.sum(rho_T * Z)]) * d3r
        centre = density_centre(rho_T, X, Y, Z, wavefunction.geometry)

        out.append(ExcitedStateDensities(vox_data, tozer, D*PM_PER_BOHR, Qctp, Mu, Pp, Pn, rho_T, mu, centre))

    return out, X, Y, Z
