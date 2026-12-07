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

The shares are those of the points of the grid given (the reduced grid of the picture,
scene_3d._reduced_grid), inside the box of the grid.
"""
from dataclasses import dataclass
from typing import Optional

import numpy as np

from quchemreport.utility_services import messages
from quchemreport.utility_services.parameters import ISOVALUE_TOLERANCE, ZERO_FIELD
from quchemreport.utility_services.settings import IsovalueRule

# Kinds whose weights are psi^2 (orbitals); the others use |f|
ORBITAL_KINDS = ("MO", "NTO")


@dataclass(frozen=True)
class Isovalue:
    """Iso-value of one picture.

    value : float or None
        The common iso-value c (surfaces at +c and -c); None for a zero field.
    mode : str
        "fixed" (the value of the rule), "min_share" or "max_share" (the bound was applied), or
        "zero" (largest absolute value below parameters.ZERO_FIELD: no surface).
    share : float
        Share of the weights (psi^2 or |f|) enclosed by the surfaces, 0-1.
    kind : str
        Kind of picture (MO, NTO, EDD, transition_density, fukui), for the labels.
    """
    value: Optional[float]
    mode: str
    share: float
    kind: str = ""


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
    if absolute.size == 0 or absolute.max() < ZERO_FIELD:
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
