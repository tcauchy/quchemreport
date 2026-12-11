"""NTOs from the printed excitation amplitudes: singular value decomposition of X + Y (X alone
without de-excitations: TDA, default printing).

Indices in cclib transitions are zero-based. Missing printed amplitudes are
unknown, not evidence of zero; weights are relative to the available amplitudes.
"""
import numpy as np

from quchemreport.utility_services.computed_data import NTOPair

# With cclib's conventions (Gaussian restricted amplitudes already scaled by
# sqrt(2)), sum(X^2) is 1 for TDA/CIS and slightly above 1 for full TD-DFT
# (X^2 - Y^2 = 1) when every amplitude is printed: amplitude_norm below is therefore
# sum X^2 - sum Y^2, 1 in both cases. A lower value means that the log omits part
# of the excitation (printing threshold of the program).
# Kept at 0.99 after measurement (Thomas Cauchy, 08/12/2026, docs/decisions/2026-12-08-amplitude-
# threshold.md): no value separates good from bad pictures. Against all the amplitudes, the
# transition density from those printed by default is off by up to 38 % (X alone; 79 % for Gaussian
# full TD-DFT, whose default log also lacks the de-excitations Y) on states between 0.99 and 0.999,
# and 0.999 would warn on every log printed by default. The computational details give instead the
# printing cutoff of each log (scanlog.amplitude_print_cutoff).
X_NORM_COMPLETE_THRESHOLD = 0.99


def amplitude_norm(transitions, deexcitations=()):
    """Completeness of the printed amplitudes of one state, compared with X_NORM_COMPLETE_THRESHOLD:
    sum X^2 - sum Y^2 over the finite printed excitations X and de-excitations Y (sum X^2 when the log
    prints no Y, exactly in TDA); None without any finite X (ORCA without TDA: weights printed, no
    coefficient).

    Why X^2 - Y^2 (Thomas Cauchy, 10/12/2026, validation/audits_20261206/point_completeness/PLAN.md):
    full TD-DFT is normalized as sum (X^2 - Y^2) = 1, so a complete set of X sums to 1 + sum Y^2 > 1
    (H2CO, every amplitude printed: sum X^2 1.0020-1.0155, X^2 - Y^2 1.0000 for every state); with
    sum X^2 alone, 4 of the 33 Gaussian states called complete in the study of 08/12/2026 missed more
    than 0.01 of X weight. Subtracting the printed Y removes their part of that overestimate; the Y
    not printed (default printing) still inflate it, which the computational details say.
    """
    x = [c for _, _, c in transitions or [] if np.isfinite(c)]
    if not x:
        return None
    y = [c for _, _, c in deexcitations or [] if np.isfinite(c)]
    return sum(c * c for c in x) - sum(c * c for c in y)


def build_nto_pairs(transitions, mo_coefficients, homos, max_pairs=2, min_weight=0.01, deexcitations=()):
    """Globally weighted, spin-resolved NTO pairs in AO coefficients, and the sum of the printed X^2.

    The pairs are the singular vectors of the transition density matrix X + Y of each spin
    (Martin, J. Chem. Phys. 2003, 118, 4775, doi:10.1063/1.1558471, eqs. 4-5, for CIS/TDA where it
    is X; Plasser, Wormit, Dreuw, J. Chem. Phys. 2014, 141, 024106, doi:10.1063/1.4885819, eq. 53, for
    any method), weighted by sigma^2 over the sum for all spins; deexcitations (occupied, virtual, Y)
    as scanlog.split_deexcitations gives them, empty in TDA or with the default printing.

    Why (Thomas Cauchy, 08/12/2026): until then X alone, also when the log printed Y. Measured on 74
    state-spins of Gaussian 09 logs printed with every amplitude (validation/revue_complete_20261128/
    point_formulas): the hole and electron NTO are the same (overlap >= 0.98 for the non-degenerate
    states), but the weight of the first pair differs by up to 0.23 (O2 S9: 0.760 with X, 0.527 with
    X + Y). The same matrix as transition_densities.transition_orbital_pairs.

    Returns
    -------
    pairs : list of NTOPair
        At most max_pairs, by decreasing weight: spin, weight, hole and electron (AO coefficients).
    x_norm : float
        Completeness of the printed amplitudes, amplitude_norm: sum X^2 - sum Y^2 since 10/12/2026
        (sum X^2 before, whatever Y was).
    """
    matrices = {}
    coefficient_arrays = [np.asarray(coefficients, dtype=float) for coefficients in mo_coefficients]
    for (occupied, spin_i), (virtual, spin_a), amplitude in list(transitions) + list(deexcitations or ()):
        if spin_i != spin_a or spin_i not in (0, 1):
            raise ValueError("Spin-changing or unknown-spin transitions are not supported")
        if spin_i >= len(mo_coefficients) or spin_i >= len(homos):
            raise ValueError("Transition spin is absent from the reference orbitals")
        coefficients = coefficient_arrays[spin_i]
        if occupied < 0 or virtual < 0 or occupied >= len(coefficients) or virtual >= len(coefficients):
            raise ValueError("Transition refers to an orbital absent from the reference coefficients")
        if occupied > homos[spin_i] or virtual <= homos[spin_i]:
            raise ValueError("Transition indices do not match the reference occupied/virtual orbitals")
        if not np.isfinite(amplitude):
            raise ValueError("Non-finite transition amplitude")
        matrices.setdefault(spin_i, {})[(occupied, virtual)] = (
            matrices.setdefault(spin_i, {}).get((occupied, virtual), 0.0) + float(amplitude)
        )
    x_norm = amplitude_norm(transitions, deexcitations)

    decompositions = []
    total = 0.0
    for spin, entries in matrices.items():
        occ = sorted({i for i, _ in entries})
        vir = sorted({a for _, a in entries})
        occ_index = {value: idx for idx, value in enumerate(occ)}
        vir_index = {value: idx for idx, value in enumerate(vir)}
        matrix = np.zeros((len(occ), len(vir)))
        for (i, a), value in entries.items():
            matrix[occ_index[i], vir_index[a]] = value
        u, singular, vh = np.linalg.svd(matrix, full_matrices=False)
        total += float(np.dot(singular, singular))
        decompositions.append((spin, occ, vir, u, singular, vh))
    if total <= 1e-20:
        raise ValueError("No nonzero excitation amplitudes were found")

    pairs = []
    for spin, occ, vir, u, singular, vh in decompositions:
        coefficients = coefficient_arrays[spin]
        for k, value in enumerate(singular):
            weight = float(value * value / total)
            if weight < min_weight or value <= 1e-12:
                continue
            pairs.append(NTOPair(spin="restricted" if len(homos) == 1 else ("alpha" if spin == 0 else "beta"),
                                 weight=weight, hole=u[:, k] @ coefficients[occ],
                                 electron=vh[k, :] @ coefficients[vir]))
    pairs.sort(key=lambda pair: pair.weight, reverse=True)
    return pairs[:max_pairs], x_norm
