"""Spin contamination of the SCF determinant of an open-shell calculation (audit finding F-SCI-4).

An unrestricted determinant is not a pure spin state: its <S^2> is above S(S+1) when higher spin states mix in. The
energies and densities of the ions give I, A and the Fukui functions, so a contaminated ion makes them doubtful; until
16/12/2026 the report read <S^2> for the excited states only and said nothing.

Measured on 16/12/2026 (studies/2026-12-16-spin-contamination; doublets, ideal 0.75): the B3LYP ions of tests/data 0.7509 to
0.7596, the B3LYP cation and anion of butadiene 0.767 and 0.759; with Hartree-Fock, 0.881 and 0.827.

For DFT, <S^2> is the one of the Kohn-Sham determinant, not of the interacting system: an indicator, as everywhere.
"""
from typing import Optional

from quchemreport.utility_services import messages
from quchemreport.utility_services.computed_data import ComputedData, SpinState
from quchemreport.utility_services.log_data import LogData

# <S^2> farther than this from S(S+1): spin contamination. Why 0.1: the value already used for the excited states of an
# open-shell reference, kept for the ions by Thomas Cauchy (16/12/2026); <S^2> itself is always shown, so a reader can
# use a stricter limit (the Hartree-Fock anion of butadiene, +0.077, is below it).
S2_CONTAMINATION = 0.1


def pure_spin_s2(multiplicity: int) -> float:
    """S(S+1) of a pure spin state of multiplicity 2S+1 (0.75 for a doublet, 2 for a triplet)."""
    spin = (multiplicity - 1) / 2
    return spin * (spin + 1)


def is_contaminated(s2: float, multiplicity: int) -> bool:
    """Whether <S^2> is more than S2_CONTAMINATION away from the pure spin state."""
    return abs(s2 - pure_spin_s2(multiplicity)) > S2_CONTAMINATION


def spin_state(log: Optional[LogData]) -> Optional[SpinState]:
    """Spin state of the SCF determinant of a log, None without a printed <S^2> (closed shells) or without log."""
    if log is None or log.results.wavefunction.scf_s2 is None or not log.molecule.multiplicity:
        return None
    s2, multiplicity = log.results.wavefunction.scf_s2, log.molecule.multiplicity
    return SpinState(log.metadata.log_file, multiplicity, s2, pure_spin_s2(multiplicity), is_contaminated(s2, multiplicity))


def compute_spin_states(computed_data: ComputedData, models: list[LogData]) -> None:
    """Spin state of every log, with one warning for the contaminated ones."""
    states = [spin_state(log) for log in models]
    computed_data.derived.wavefunction.spin_states = states
    for state in dict.fromkeys(f"{s.log_file}: spin contamination, <S^2> = {s.s2:.4f} instead of {s.pure_s2:.2f}"
                               for s in states if s is not None and s.contaminated):
        messages.warning(f"{state}; its energy and densities are approximate.")
