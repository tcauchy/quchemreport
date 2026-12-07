"""Picture of the ground-state dipole moment beside the topology (Thomas Cauchy's decisions of
06/12/2026): an option off by default (output.include.molecule.ground_state_dipole), the arrow
centred on the origin used by the program, the direction of output.dipole_convention (physics by
default), written in the caption, with a sentence for an ion, whose dipole depends on the origin.
It replaces the ground-state arrow of the DIP pictures removed the same day.
"""
from types import SimpleNamespace

import pytest

from quchemreport.config.yaml_loader import ConfigError
from quchemreport.report_generator.molecule import gsdip_caption
from tests.test_yaml_unknown_keys import load


def computed(charge):
    """Stand-in with the moments of formaldehyde (Gaussian 09: 2.2237 D along -z) as the reference."""
    return SimpleNamespace(results=SimpleNamespace(wavefunction=SimpleNamespace(
        moments=[[[0.0, 0.0, 0.0], [0.0, 0.0, -2.2237]]])),
        molecule=SimpleNamespace(charges=[charge]))


def test_caption_of_a_neutral_molecule():
    text = gsdip_caption(computed(0), 0, "physics")
    assert text.startswith("Ground-state dipole moment, 2.22 D, drawn from the negative to the positive end "
                           "(physics convention")
    assert "centre of nuclear charges" in text and "centre of mass" in text
    assert "For an ion" not in text


def test_caption_of_an_ion_in_the_chemistry_convention():
    text = gsdip_caption(computed(1), 0, "chemistry")
    assert "from the positive to the negative end (chemistry convention)" in text
    assert text.endswith("For an ion the dipole moment depends on this origin: the arrow is not a property "
                         "of the molecule alone.")


def test_options_off_and_physics_by_default(tmp_path):
    config, _ = load(tmp_path)
    assert config.output.include.molecule.ground_state_dipole is False
    assert config.output.dipole_convention == "physics"


def test_wrong_convention_stops(tmp_path):
    def change(cfg):
        cfg["output"]["dipole_convention"] = "chemists"
    with pytest.raises(ConfigError, match="dipole_convention must be physics or chemistry"):
        load(tmp_path, change)
