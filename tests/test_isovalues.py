"""Iso-values of the 3D pictures (data_enrichment.isovalues, output.isovalues): fixed value,
bounds of the enclosed share, tolerance, one common value for both signs, YAML settings.

Replaces tests/test_iso_values.py (scene_3d.iso_values, a share of the sum of each sign),
removed with that rule on 08/12/2026 (docs/decisions/2026-12-08-isovalues.md).
"""
import numpy as np
import pytest
import yaml
from pydantic import ValidationError

from quchemreport.config.config import Isovalues
from quchemreport.data_enrichment.isovalues import Isovalue, cutoffs, isovalue
from quchemreport.utility_services.parameters import DEFAULT_ISOVALUES
from quchemreport.utility_services.settings import IsovalueRule, isovalue_rules

x = np.linspace(-6, 6, 61)
X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
R2 = X**2 + Y**2 + Z**2
MO_RULE = IsovalueRule(0.05, 0.30, 0.80)
DENSITY_RULE = IsovalueRule(0.0025, 0.15, 0.50)


def share(data, c, orbital=True):
    w = data**2 if orbital else np.abs(data)
    return w[np.abs(data) >= c].sum() / w.sum()


def normalized(field):
    """Orbital normalized on the grid (step 0.2 bohr), so that 0.05 has its usual meaning."""
    return field / np.sqrt((field**2).sum() * 0.2**3)


def test_fixed_value_kept_within_the_bounds():
    """A 2p-like orbital (exponent 0.5): 0.05 encloses 30-80 % of psi^2, so 0.05 is kept."""
    orbital = normalized(X * np.exp(-0.5 * np.sqrt(R2)))
    assert 0.30 < share(orbital, 0.05) < 0.80
    iso = isovalue(orbital, "MO", MO_RULE)
    assert (iso.value, iso.mode) == (0.05, "fixed")
    assert iso.share == pytest.approx(share(orbital, 0.05))


def test_diffuse_orbital_gets_the_lower_bound():
    """A diffuse orbital (Gaussian exponent 0.04) holds little above 0.05: the iso-value
    enclosing 30 %."""
    orbital = normalized(X * np.exp(-0.04 * R2))
    assert share(orbital, 0.05) < 0.30
    iso = isovalue(orbital, "MO", MO_RULE)
    assert iso.mode == "min_share"
    assert iso.value < 0.05
    assert iso.share == pytest.approx(0.30, abs=0.01)


def test_compact_orbital_gets_the_upper_bound():
    """A compact orbital (exponent 2): 0.05 encloses almost everything, the iso-value of 80 %."""
    orbital = normalized(X * np.exp(-2.0 * np.sqrt(R2)))
    assert share(orbital, 0.05) > 0.80
    iso = isovalue(orbital, "NTO", MO_RULE)
    assert iso.mode == "max_share"
    assert iso.value > 0.05
    assert iso.share == pytest.approx(0.80, abs=0.01)


def test_tolerance_keeps_the_fixed_value():
    """A bound whose iso-value is within 5 % of the fixed value leaves the fixed value."""
    orbital = normalized(X * np.exp(-0.04 * R2))
    c30 = isovalue(orbital, "MO", MO_RULE).value
    near = IsovalueRule(c30 * 1.04, 0.30, 0.80)      # 4 % above the iso-value of 30 %
    iso = isovalue(orbital, "MO", near)
    assert (iso.value, iso.mode) == (near.value, "fixed")
    far = IsovalueRule(c30 * 1.10, 0.30, 0.80)
    assert isovalue(orbital, "MO", far).mode == "min_share"


def test_density_weights_are_the_absolute_values():
    """For a density the share is that of |f|, not f^2: different bound for the same data."""
    density = 0.02 * np.exp(-R2) - 0.004 * np.exp(-0.3 * R2)
    iso = isovalue(density, "EDD", DENSITY_RULE)
    assert iso.share == pytest.approx(share(density, iso.value, orbital=False))
    assert iso.share != pytest.approx(share(density, iso.value, orbital=True))


def test_one_common_value_for_both_signs():
    """Both signs are drawn at the same +/-c (the former rule inflated the weaker sign); a sign
    whose values stay below c gets no surface."""
    density = 0.05 * np.exp(-((X - 1.5)**2 + Y**2 + Z**2)) - 0.005 * np.exp(-((X + 1.5)**2 + Y**2 + Z**2))
    fixed = isovalue(density, "EDD", IsovalueRule(0.0025, 0.0, 1.0))
    assert cutoffs(density, fixed) == (0.0025, -0.0025)
    bounded = isovalue(density, "EDD", DENSITY_RULE)
    assert bounded.value > 0.005
    assert cutoffs(density, bounded) == (bounded.value, None)


def test_absent_sign_and_zero_field():
    """No surface for a sign absent beyond c (1s orbital); none at all for a zero field."""
    orbital = normalized(np.exp(-np.sqrt(R2)))
    iso = isovalue(orbital, "MO", MO_RULE)
    assert cutoffs(orbital, iso) == (iso.value, None)
    assert cutoffs(-orbital, iso) == (None, -iso.value)
    zero = isovalue(np.zeros(10), "EDD", DENSITY_RULE)
    assert zero == Isovalue(None, "zero", 0.0, "EDD")
    assert cutoffs(np.zeros(10), zero) == (None, None)


def test_numerical_zero_is_a_zero_field():
    """O2 T3 (Gaussian): the transition density is 4e-17 at most, zero by symmetry; any share rule
    drew noise (studies/2026-12-08-zero-transition-density, 08/12/2026). Below ZERO_FIELD = 1e-6:
    no surface; the weakest real field of the study (1.06e-2 at most) keeps its iso-value."""
    noise = 4e-17 * np.sin(7 * X) * np.cos(3 * Y) * np.exp(-R2)
    iso = isovalue(noise, "transition_density", DENSITY_RULE)
    assert (iso.value, iso.mode, iso.kind) == (None, "zero", "transition_density")
    assert cutoffs(noise, iso) == (None, None)
    weak = 1.06e-2 * np.sin(X) * np.exp(-R2)
    assert isovalue(weak, "transition_density", DENSITY_RULE).mode != "zero"


def test_bounds_0_and_100_always_keep_the_fixed_value():
    orbital = normalized(X * np.exp(-0.04 * R2))
    assert isovalue(orbital, "MO", IsovalueRule(0.05, 0.0, 1.0)).mode == "fixed"


def test_defaults_and_example_yaml():
    """Without output.isovalues: parameters.DEFAULT_ISOVALUES (0.05 in 30-80 % for the orbitals,
    0.0025 in 15-50 % for the densities); example.yaml repeats them."""
    rules = isovalue_rules(Isovalues().as_dict())
    assert rules["MO"] == rules["NTO"] == IsovalueRule(0.05, 0.30, 0.80)
    for kind in ("EDD", "transition_density", "fukui"):
        assert rules[kind] == IsovalueRule(0.0025, 0.15, 0.50)
    with open("example.yaml") as f:
        given = yaml.safe_load(f)["output"]["isovalues"]
    for kind, (value, low, high) in DEFAULT_ISOVALUES.items():
        assert given[kind] == {"value": value, "min_share": 100 * low, "max_share": 100 * high}


def test_partial_yaml_keeps_the_other_defaults():
    rules = isovalue_rules(Isovalues(**{"MO": {"value": 0.03}, "EDD": {"min_share": 0, "max_share": 100}}).as_dict())
    assert rules["MO"] == IsovalueRule(0.03, 0.30, 0.80)
    assert rules["EDD"] == IsovalueRule(0.0025, 0.0, 1.0)
    assert rules["NTO"] == IsovalueRule(0.05, 0.30, 0.80)


@pytest.mark.parametrize("wrong", [{"MO": {"value": 0}}, {"MO": {"min_share": 120}},
                                   {"EDD": {"min_share": 60}},            # above the default 50
                                   {"MO": {"min_share": 50, "max_share": 40}},
                                   {"MO": {"valeur": 0.05}}, {"dual_descriptor": {"value": 0.001}}])
def test_wrong_isovalues_are_refused(wrong):
    with pytest.raises(ValidationError):
        Isovalues(**wrong)


def test_caption_rule_and_picture_label():
    """Captions give the rule with its unit and bounds; each picture its iso-value and share
    (the maintainer's request of 08/12/2026: both the iso-value and the %)."""
    from quchemreport.data_enrichment.isovalues import PictureIsovalues
    from quchemreport.report_generator.layout import isovalue_label, isovalue_rule_text
    rules = isovalue_rules(Isovalues().as_dict())
    drawn = PictureIsovalues(rules, {"img-log3-EDD-S1.png": Isovalue(0.0218, "max_share", 0.5),
                                     "img-zero.png": Isovalue(None, "zero", 0.0, "transition_density")})
    assert isovalue_rule_text("MO", drawn) == (
        r"Surfaces at $\pm$0.05 bohr$^{-3/2}$, or at the value enclosing 30\,\% (80\,\%) of $\psi^2$ when "
        r"0.05 encloses less (more); under each picture, its iso-value and the share of $\psi^2$ it encloses.")
    assert r"$\pm$0.0025 e/bohr$^{3}$" in isovalue_rule_text("EDD", drawn)
    assert r"15\,\% (50\,\%) of $|f|$" in isovalue_rule_text("fukui", drawn)
    assert isovalue_label("out/img-log3-EDD-S1.png", drawn) == r" ($\pm$0.0218, 50\,\%)"
    assert isovalue_label("img-log3-EDD-S1.png", drawn, "hole ") == r" (hole $\pm$0.0218, 50\,\%)"
    assert isovalue_label("img-zero.png", drawn) == " (zero transition density)"
    assert isovalue_label("other.png", drawn) == ""
    fixed = PictureIsovalues(isovalue_rules({"MO": {"min_share": 0.0, "max_share": 1.0}}), {})
    assert isovalue_rule_text("MO", fixed).startswith(r"Surfaces at $\pm$0.05 bohr$^{-3/2}$; under each")


def test_transition_density_caption_names_the_zero_states():
    from quchemreport.data_enrichment.isovalues import PictureIsovalues
    from quchemreport.report_generator.excited_states import transition_density_caption
    from quchemreport.utility_services.settings import surface_colors
    drawn = PictureIsovalues(isovalue_rules(), {})
    caption = transition_density_caption(False, [], "TD.log", colors=surface_colors(), isovalues=drawn, zero=["T3"])
    assert r"No surface for T3: the transition density is zero everywhere (below $10^{-6}$ e/bohr$^{3}$), e.g. by symmetry." in caption
    assert "No surface" not in transition_density_caption(False, [], "TD.log", colors=surface_colors(), isovalues=drawn)
