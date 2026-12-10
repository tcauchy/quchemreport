"""Iso-values of the iso-surfaces of the 3D pictures (orbitals, NTO, density differences,
transition densities, Fukui functions, dual descriptor).

Rule (Thomas Cauchy, 08/12/2026; study and pictures in docs/decisions/2026-12-08-isovalues.md):
one common iso-value +/-c for both signs, a fixed value by default (0.05 bohr^-3/2 for the
orbitals, 0.0025 e/bohr^3 for the densities, parameters.DEFAULT_ISOVALUES), kept while the
surfaces enclose between a lower and an upper share of the weights (30-80 % of psi^2 for the
orbitals, 15-50 % of |f| for the densities); beyond, the iso-value enclosing the bound. The
weights are psi^2 for an orbital (its probability density) and |f| for a density-like quantity.

Why:
- A fixed value, as in most programs and papers, lets the pictures of a series of molecules be
  compared: a delocalized orbital of a longer chain has smaller amplitudes and looks smaller.
- The lower bound: a diffuse (Rydberg-like) orbital or a weak density holds almost nothing
  above the fixed value (camphor LUMO+1: 9 % of psi^2 at 0.05; azulene NTO of S5: 2 %; the
  azulene transition density of S5: 11 % of |f| at 0.0025) and would look empty.
- The upper bound: in a small molecule the fixed density value encloses most of |f| and the
  surfaces merge into one blob (H2CO Fukui f-: 82 %, EDD of S1: 88 %); the orbitals of a small
  molecule get tighter lobes (acetone HOMO 0.0615).
- One common value for both signs: the former rule (until 08/12/2026) took, for each sign
  separately, the iso-value holding 20 % (orbitals) or 30 % (others) of the sum of the values of
  that sign. It inflated the weaker sign (azulene EDD of S5: +0.00067 / -0.0087) and missed lobes
  (ferrocene EDD of S1 almost empty, push-pull EDD of S1 without the amine).
- Rejected: a fixed value alone (empty pictures of diffuse orbitals), a share alone (no
  comparison between molecules), lower bounds only (min(fixed, share) at 50 % or 70 %: bulky
  diffuse densities, too many Rydberg lobes; Thomas Cauchy on the picture boards).
- Known limit, accepted by Thomas Cauchy: the 50 % upper bound of the densities leaves out the
  weaker, spread-out part of a density whose |f| is dominated by compact regions (push-pull
  H2N-CH=CH-NO2: the EDD of S1 at 50 % shows only the NO2 group; ferrocene: only Fe).

The shares are those of the points of the grid given (the reduced grid of the picture:
picture_isovalue, PICTURE_GRID), inside the box of the grid. The iso-values of the pictures are
computed with the other results (picture_isovalues, called by compute.compute_data) and stored beside
their grids in ComputedData; the pictures stage only draws them (audit point E1, 09/12/2026).
"""
from dataclasses import dataclass
from typing import Optional

import numpy as np

from quchemreport.data_enrichment import orbitals_on_grid
from quchemreport.utility_services import messages
from quchemreport.utility_services.computed_data import ComputedData, Isovalue
from quchemreport.utility_services.parameters import ISOVALUE_TOLERANCE, ZERO_FIELD
from quchemreport.utility_services.settings import ImageSettings, IsovalueRule

# Kinds whose weights are psi^2 (orbitals); the others use |f|
ORBITAL_KINDS = ("MO", "NTO")

# Grid of the picture of each kind: every k-th point of the computed grid, k being
# ImageSettings.reduction_<category> (output.image_grid_reduction for "smooth",
# image_grid_reduction_sensitive for "sensitive"). The drawing functions take their category from
# here (visualization_engine.scene_3d._reduced_grid), so that the iso-value is computed on the
# points that are drawn. Why two categories: the orbitals are smooth; the density differences and
# Fukui functions have small lobes that a coarser grid loses (output.image_grid_reduction_sensitive).
PICTURE_GRID = {"MO": "smooth", "NTO": "smooth", "EDD": "sensitive", "transition_density": "sensitive",
                "fukui": "sensitive"}


@dataclass(frozen=True)
class PictureIsovalues:
    """Iso-value rules of a report and iso-value of every picture drawn, for the captions.

    rules : dict
        kind -> settings.IsovalueRule (ImageSettings.isovalues).
    pictures : dict
        File name of each picture (without folder) -> Isovalue, as returned by
        visualization_engine.generate_visualization.generate_visualization.
    """
    rules: dict
    pictures: dict


def _value_at_share(absolute: np.ndarray, weights: np.ndarray, share: float) -> float:
    """Value c of |f| such that the points with |f| >= c hold `share` of the weights."""
    order = np.argsort(absolute)[::-1]
    cumulated = np.cumsum(weights[order])
    k = int(np.searchsorted(cumulated, share * cumulated[-1]))
    return float(absolute[order][min(k, absolute.size - 1)])


def zero_field(data: np.ndarray) -> bool:
    """True when the largest absolute value of data is below parameters.ZERO_FIELD (or data is
    empty): the field is zero, its values are rounding noise.

    The one test of "zero" of the package: the picture of such a field has no iso-surface
    (isovalue) and the centre of such a transition density is the centroid of the atoms
    (transition_densities.density_centre), so that both always go together.
    """
    absolute = np.abs(np.asarray(data, dtype=float))
    return absolute.size == 0 or float(absolute.max()) < ZERO_FIELD


def isovalue(data: np.ndarray, kind: str, rule: IsovalueRule) -> Isovalue:
    """Common iso-value of a picture of the given kind (MO, NTO, EDD, transition_density, fukui).

    The fixed value of the rule is kept while it encloses between rule.min_share and
    rule.max_share of the weights, or when the iso-value of the bound differs from it by less
    than ISOVALUE_TOLERANCE (relative); otherwise the iso-value of the bound.
    """
    f = np.asarray(data, dtype=float).ravel()
    absolute = np.abs(f)
    weights = f * f if kind in ORBITAL_KINDS else absolute
    total = weights.sum()
    if zero_field(f):
        messages.debug(f"A {kind} picture is a zero field (largest value "
                       f"{absolute.max() if absolute.size else 0:.2g}): no iso-surface.")
        return Isovalue(None, "zero", 0.0, kind)
    c, mode = rule.value, "fixed"
    share = weights[absolute >= c].sum() / total
    for bound, outside, name in ((rule.min_share, share < rule.min_share, "min_share"),
                                 (rule.max_share, share > rule.max_share, "max_share")):
        if outside:
            bounded = _value_at_share(absolute, weights, bound)
            if abs(bounded - rule.value) > ISOVALUE_TOLERANCE * rule.value:
                c, mode = bounded, name
                share = weights[absolute >= c].sum() / total
    messages.debug(f"Iso-value of a {kind} picture: +/-{c:.4g} ({mode}), {100 * share:.0f} % of "
                   + ("psi^2" if kind in ORBITAL_KINDS else "|f|") + " enclosed")
    return Isovalue(float(c), mode, float(share), kind)


def cutoffs(data: np.ndarray, iso: Isovalue) -> tuple[Optional[float], Optional[float]]:
    """Positive and negative iso-values to draw (+c, -c), None for a sign with no point beyond
    c (no surface drawn for it, e.g. the positive-only orbital 1s or the empty sign of a
    Fukui function)."""
    if iso.value is None:
        return None, None
    f = np.asarray(data)
    return (iso.value if (f >= iso.value).any() else None,
            -iso.value if (f <= -iso.value).any() else None)


def picture_isovalue(data: np.ndarray, kind: str, images: ImageSettings) -> Isovalue:
    """Iso-value of the picture of data (one grid, full) of the given kind: isovalue on every k-th
    point of each axis, the points drawn (PICTURE_GRID, scene_3d._reduced_grid)."""
    k = getattr(images, "reduction_" + PICTURE_GRID[kind])
    data = np.asarray(data)
    if k > 1:
        data = data[(slice(None, None, k),) * 3]
    return isovalue(data, kind, images.isovalues[kind])


def picture_isovalues(computed_data: ComputedData, compute_flags, images: ImageSettings) -> None:
    """Iso-value of every iso-surface picture, stored beside its grid in computed_data: the MO of the
    reference, the Fukui functions and dual descriptor, and the density difference and charge
    transition density of the excited states and of the optimized excited states.

    Why here (audit point E1, 09/12/2026): the iso-value and the share it encloses are numbers of the
    report (captions); they were computed while drawing, so that they were in no result and could not
    be given without the pictures. Computed for the grids the pictures stage draws (the same flags
    and conditions); the NTO pictures, whose grids are not kept, by nto_isovalues.
    Called once the grids are final: the charge transition density is made in place from the
    transition density by chiroptics.transition_dipole.
    """
    derived = computed_data.derived
    if compute_flags.compute_MO_diagrams:
        diagrams = derived.wavefunction.MO_analysis.MO_diagrams
        for spin_set in (diagrams.alpha, diagrams.beta, diagrams.restricted):
            if spin_set is not None and spin_set.discretized_MO_voxels is not None:
                spin_set.isovalues = [picture_isovalue(v, "MO", images) for v in spin_set.discretized_MO_voxels]
    if compute_flags.compute_fukui_functions:
        fukui = derived.reactivity.fukui_functions
        for function in (fukui.f_plus, fukui.f_minus, fukui.dual_descriptor):
            if function is not None and function.voxels is not None:
                function.isovalue = picture_isovalue(function.voxels, "fukui", images)
    if compute_flags.compute_ES_transitions_and_EDD:
        excited = derived.excited_states
        for log_idx, densities in enumerate(excited.ES_densities):
            lambdas = excited.Tozer_lambda[log_idx]
            dipoles = excited.transition_dipoles[log_idx]
            for k, d in enumerate(densities or []):
                # pictures drawn for the states with a lambda index, the transition density for
                # those with a transition dipole (generate_visualization.output_ES_EDD_and_transition_density)
                if d is None or lambdas is None or lambdas[k] is None:
                    continue
                d.edd_isovalue = picture_isovalue(d.edd, "EDD", images)
                if dipoles is not None and dipoles[k] is not None and d.transition_density is not None:
                    d.transition_density_isovalue = picture_isovalue(d.transition_density, "transition_density", images)
    if compute_flags.compute_optimized_ES_transitions_and_EDD:
        optimized = derived.optimized_excited_states
        for log_idx, densities in enumerate(optimized.ES_densities):
            # only the emitting state (generate_visualization.output_optimized_ES_EDD)
            d = densities[0] if densities else None
            if d is None:
                continue
            d.edd_isovalue = picture_isovalue(d.edd, "EDD", images)
            dipoles = optimized.transition_dipoles[log_idx]
            if dipoles is not None and any(t is not None for t in dipoles) and d.transition_density is not None:
                d.transition_density_isovalue = picture_isovalue(d.transition_density, "transition_density", images)


def nto_pictures_drawn(computed_data: ComputedData, compute_flags, verbosity: str) -> bool:
    """The NTO pictures are drawn (generate_visualization.output_nto_images): NTO switched on
    (output.include.excited_states.natural_transition_orbitals), a reference for their orbitals,
    and a verbosity with pictures (not "text"). The one test of both stages, so that the iso-values
    are computed for exactly the pictures drawn."""
    return (bool(compute_flags.compute_ES_NTO) and computed_data.derived.excited_states.nto_reference is not None
            and verbosity != "text")


def nto_isovalues(computed_data: ComputedData, images: ImageSettings, nproc: int) -> None:
    """Iso-values of the hole and electron pictures of every NTO pair, stored in NTOPair.isovalues.

    The pair is evaluated on the grid of its pictures (orbitals_on_grid.nto_picture_grid, already
    reduced: isovalue, not picture_isovalue), its iso-values kept and the grid dropped; the pictures
    stage evaluates it again to draw it (why, with the measurements: nto_picture_grid). Call only
    when nto_pictures_drawn is true.
    """
    excited = computed_data.derived.excited_states
    for states in excited.nto_pairs:
        for state in states or []:
            for pair in state.pairs:
                values, *_ = orbitals_on_grid.nto_picture_grid(excited.nto_reference, pair, images, nproc)
                pair.isovalues = tuple(isovalue(v, "NTO", images.isovalues["NTO"]) for v in values)
