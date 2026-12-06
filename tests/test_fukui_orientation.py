"""Fukui functions only from single points at the geometry and orientation of the reference.

Finding 1.5 of the review of 28/11/2026 (validation/revue_complete_20261128/JOURNAL.md and
point_1.5/): the density of an ion is computed at its own coordinates on the grid of the
reference, so a single point in another orientation gives a wrong Fukui function. The quality
checks did not see it (the nuclear repulsion does not change with a rotation). Measured with
orca6/h2co_rotated/SPplus_rot90x.out (the H2CO cation of orca6/h2co/SPplus.out rotated by 90
degrees about x, ORCA keeping the input orientation): f- still integrates to 0.9986 electron,
but the integral of |f-| is 20.6 instead of 1.32, its extrema are +-102 instead of +-0.3
e/bohr^3, and its correlation with the correct grid is -0.10; the report was made without any
message.
"""
import contextlib
import io

import numpy as np
import pytest

from quchemreport.data_enrichment import reactivity
from quchemreport.utility_services.computed_data import init_computed_data
from quchemreport.utility_services.parameters import DEFAULT_NPROC
from tests.helpers import read_steps


@pytest.fixture(scope="module")
def h2co():
    ref = read_steps("orca6/h2co/OPT_FREQ.out", "orca")[0]
    cation = read_steps("orca6/h2co/SPplus.out", "orca")[-1]
    rotated = read_steps("orca6/h2co_rotated/SPplus_rot90x.out", "orca")[-1]
    return ref, cation, rotated


def fukui(ref, sp_minus):
    cd = init_computed_data(2)
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):   # warnings: stderr (step 11.2)
        reactivity.compute_fukui_functions(cd, ref, None, sp_minus, 0.3, nproc=DEFAULT_NPROC)
    return cd.derived.reactivity.fukui_functions, out.getvalue()


def test_rotated_single_point_gives_no_fukui_grid(h2co):
    ref, _, rotated = h2co
    functions, output = fukui(ref, rotated)
    assert functions.SP_minus is None
    # (in a report the name is the one of the YAML file, set by scanlog.process_logfile)
    assert rotated.metadata.log_file in output and "orientation" in output


def test_single_point_at_the_reference_geometry_is_used(h2co):
    ref, cation, _ = h2co
    functions, _ = fukui(ref, cation)
    f = functions.SP_minus.rho_voxels
    assert f.sum() * 0.3 ** 3 == pytest.approx(1.0, abs=0.02)


def test_orientation_does_not_matter_for_global_and_condensed_values(h2co):
    """Energies and atomic charges do not depend on the orientation: kept for a rotated log."""
    ref, cation, rotated = h2co
    values = []
    for sp in (cation, rotated):
        cd = init_computed_data(2)
        with contextlib.redirect_stdout(io.StringIO()):
            reactivity.compute_CDFT_global_indices(cd, ref, None, sp)
        values.append((cd.results.wavefunction.I, np.array(cd.results.wavefunction.fminus_lambda_mulliken)))
    assert values[1][0] == pytest.approx(values[0][0], abs=1e-6)        # eV
    np.testing.assert_allclose(values[1][1], values[0][1], atol=1e-5)


def test_ion_of_the_same_geometry_preferred(h2co):
    """Two logs of the charge wanted: the one at the reference geometry is taken, and said."""
    ref, cation, rotated = h2co
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):   # warnings: stderr (step 11.2)
        chosen = reactivity.ion_single_point([ref, rotated, cation], [0, 1, 1], 1, ref)
    assert chosen is cation
    assert cation.metadata.log_file in out.getvalue()
