"""Names of the picture files (utility_services.naming, step 9 of the review, 04/12/2026).

The names are written out in full, as the visualization and the report built them before step 9
(prefix "img-log<k>" of generate_visualization + suffix of the viz_* / visu_plots functions; whole
f-strings in the report): the reference snapshots hold pictures of these names, and a renamed
file would leave a picture out of the reports without a message. Each name must also be one of
the files that output.if_exists: overwrite deletes (output_folder.OWN_FILES).
"""
import pytest

from quchemreport.execution_engine.output_folder import OWN_FILES
from quchemreport.utility_services import naming

NAMES = [
    (naming.topology_picture(0), "img-log1-TOPOLOGY.png"),
    (naming.mo_picture(2, "HOMO-1"), "img-log3-MO-HOMO-1.png"),
    (naming.mo_picture(0, "LUMO_beta"), "img-log1-MO-LUMO_beta.png"),
    (naming.mep_picture(0), "img-log1-MEP.png"),
    (naming.mep_colorbar_picture(0), "img-log1-MEP_colorbar.png"),
    (naming.fukui_picture("SP_plus"), "img-fukui-SP_plus.png"),
    (naming.fukui_picture("SP_minus"), "img-fukui-SP_minus.png"),
    (naming.dual_descriptor_picture(), "img-Fdual.png"),
    (naming.edd_picture(2, "S1"), "img-log3-EDD-S1.png"),
    (naming.edd_picture(2, "3"), "img-log3-EDD-3.png"),
    (naming.edd_picture(5, "T1", emission=True), "img-log6-emi-EDD-T1.png"),
    (naming.transition_density_picture(2, "S2"), "img-log3-TDEN-S2.png"),
    (naming.transition_density_picture(5, "S1", emission=True), "img-log6-emi-TDEN-S1.png"),
    (naming.transition_dipole_picture(2, "S2"), "img-log3-TDIP-S2.png"),
    (naming.transition_dipole_picture(5, "S1", emission=True), "img-log6-emi-TDIP-S1.png"),
    (naming.dipole_picture(2, "S2"), "img-log3-DIP-S2.png"),
    (naming.dipole_picture(5, "S1", emission=True), "img-log6-emi-DIP-S1.png"),
    (naming.nto_picture(2, "S1", 1, "hole"), "img-log3-NTO-S1-pair1-MO-hole.png"),
    (naming.nto_picture(2, "T2", 2, "electron"), "img-log3-NTO-T2-pair2-MO-electron.png"),
    (naming.absorption_spectrum_picture(2), "img-log3-UV-Abso-Spectrum.png"),
    (naming.cd_spectrum_picture(2), "img-log3-UV-CD-Spectrum.png"),
    (naming.emission_spectrum_picture(5), "img-log6-UV-Emi-Spectrum.png"),
    (naming.cpl_spectrum_picture(5), "img-log6-UV-CD-Emi-Spectrum.png"),
    (naming.phosphorescence_spectrum_picture(5), "img-log6-Phospho-Spectrum.png"),
    (naming.jablonski_picture(5), "img-log6-Jablonski.png"),
]


@pytest.mark.parametrize("name, expected", NAMES)
def test_picture_names_are_unchanged(name, expected):
    assert name == expected
    assert OWN_FILES.match(name) and OWN_FILES.match(naming.second_view(name))


def test_second_view():
    assert naming.second_view("img-log1-MEP.png") == "img-log1-MEP_cam2.png"
    assert naming.second_view("img-fukui-SP_plus.png") == "img-fukui-SP_plus_cam2.png"
    with pytest.raises(ValueError):
        naming.second_view("img-log1-MEP")
