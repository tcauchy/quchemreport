"""Global conceptual DFT indices from the energies alone (audit point A4 c, 08/12/2026).

A, I, Chi, Eta, Omega and DeltaN need only the energies of the reference and of the two ions
(Parr, Szentpaly, Liu, J. Am. Chem. Soc. 1999, 121, 1922, doi:10.1021/ja983494x, eqs. 3, 5, 6);
until 08/12/2026 they were left out when a log had no Mulliken charges. Real logs of tests/data
(H2CO, Gaussian 09, PBE0/6-31G(d)): the N+1 system is SPminus.log (the anion), the N-1 system
SPplus.log (the cation).
"""
import pytest

from quchemreport.data_enrichment import conceptual_dft
from quchemreport.utility_services import messages
from quchemreport.utility_services.units import EV_PER_HARTREE
from tests.helpers import read_steps


def models(drop_charges):
    ref, anion, cation = (read_steps(f"gaussian/h2co/{name}.log")[-1] for name in ("OPT", "SPminus", "SPplus"))
    assert anion.molecule.charge == -1 and cation.molecule.charge == 1
    for m in drop_charges:
        # as a log whose charges cclib does not read: the field keeps its default, None (an
        # assignment of None is refused by the validation of the model)
        {"ref": ref, "anion": anion, "cation": cation}[m].results.wavefunction.__dict__["Mulliken_partial_charges"] = None
    return ref, anion, cation


@pytest.mark.parametrize("drop", [(), ("anion",), ("ref",), ("ref", "anion", "cation")])
def test_global_indices_need_only_the_energies(drop, monkeypatch):
    monkeypatch.setattr(messages, "warning", lambda text: None)
    ref, anion, cation = models(drop)
    E = lambda m: m.results.wavefunction.total_molecular_energy
    A = (E(ref) - E(anion)) * EV_PER_HARTREE
    I = (E(cation) - E(ref)) * EV_PER_HARTREE
    out = conceptual_dft.CDFT_indices(ref, anion, cation)
    assert out.A == pytest.approx(A, abs=1e-12) and out.I == pytest.approx(I, abs=1e-12)
    chi, eta = (I + A) / 2, I - A
    assert (out.chi, out.eta, out.omega, out.delta_n) == pytest.approx((chi, eta, chi * chi / (2 * eta), chi / eta), abs=1e-12)
    if drop:
        assert out.dual_mulliken is None                  # no condensed dual descriptor without charges
    else:
        assert out.dual_mulliken is not None


def test_negative_electron_affinity_is_warned(monkeypatch):
    warnings = []
    monkeypatch.setattr(messages, "warning", lambda text: warnings.append(text))
    ref, anion, cation = models(())
    A = conceptual_dft.CDFT_indices(ref, anion, cation).A
    assert A < 0                                           # H2CO anion unbound at PBE0/6-31G(d): -2.10 eV
    assert len(warnings) == 1 and "electron affinity A = -2.104 eV < 0" in warnings[0]
