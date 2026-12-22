"""Status of each section of the report (audit point B3, the maintainer's decisions of 08/12/2026: one status
per section, with its reason; in the JSON export and in a table at the end of the report).

A status is one of STATUSES:
- computed: the results are there;
- approximate: there, but known to be approximate (incomplete printed amplitudes, printing cutoff of the
  amplitudes: _printing_limits);
- unavailable: not possible with these logs (no MO coefficients, no excited states, not enough memory...);
- not requested: switched off in the YAML file;
- failed: an error stopped it (a bug of QuChemReport: the run says so).

The places that skip or approximate a section record it with mark() at the time they warn the user; at the
end of the computations, finalize() completes every section from what was requested and what exists: a section
with marks keeps them, and gets "computed" beside them when its results exist (skipped for one log, computed
for another); several marks of one section (several logs) are all kept.
"""
from quchemreport.data_enrichment.nto import X_NORM_COMPLETE_THRESHOLD
from quchemreport.utility_services.computed_data import ComputedData, SectionStatus
from quchemreport.utility_services.parameters import (CHIRAL_MIRROR_RMSD, CHIRAL_ROTATORY_STRENGTH,
                                                       PRINT_EVERY_AMPLITUDE)
from quchemreport.utility_services import messages

STATUSES = ("computed", "approximate", "unavailable", "not requested", "failed")

# Sections, in the order of the report: key -> (title, flag of ComputeFlags that requests it; None: see
# _requested)
SECTIONS = {
    "molecular_orbitals": ("Molecular orbitals", "compute_MO_diagrams"),
    "mep": ("Molecular electrostatic potential", "compute_MEP_maps"),
    "population_analysis": ("Population analysis", "compute_population_analysis_indices"),
    "thermochemistry": ("Frequencies and thermochemistry", None),
    "cdft_indices": ("Conceptual DFT indices", "compute_CDFT_global_indices"),
    "fukui_functions": ("Fukui functions", "compute_fukui_functions"),
    "excited_states": ("Excited states: transitions and density differences", "compute_ES_transitions_and_EDD"),
    "absorption_spectrum": ("Absorption spectrum", "compute_ES_absorption_spectrum"),
    "cd_spectrum": ("CD spectrum", "compute_ES_CD_spectrum"),
    "nto": ("Natural transition orbitals", "compute_ES_NTO"),
    "emission": ("Optimized excited states: emission", "compute_optimized_ES_transitions_and_EDD"),
    "emission_spectrum": ("Emission spectrum", "compute_optimized_ES_emission_spectrum"),
    "cpl_spectrum": ("CPL spectrum", "compute_optimized_ES_CPL_spectrum"),
    "phosphorescence": ("Phosphorescence", None),
}


def mark(computed_data: ComputedData, section: str, status: str, reason: str = None, log_file: str = None) -> None:
    """Record the status of a section (see the module docstring)."""
    if section not in SECTIONS or status not in STATUSES:
        raise ValueError(f"unknown section or status: {section!r}, {status!r}")
    if computed_data.derived.section_status is None:
        computed_data.derived.section_status = []
    computed_data.derived.section_status.append(SectionStatus(section, status, reason, log_file))


def _requested(section: str, compute_flags, config) -> bool:
    """Whether the YAML file asks for a section (output.include, through ComputeFlags)."""
    if section == "thermochemistry":
        include = config.output.include.frequencies
        return bool(include.thermo_data or include.IR_spectrum)
    if section == "phosphorescence":         # drawn with the emission spectrum
        return bool(compute_flags.compute_optimized_ES_emission_spectrum)
    return bool(getattr(compute_flags, SECTIONS[section][1]))


def _chiroptical(cd: ComputedData, spectra) -> list:
    """Spectra (CD or CPL, one per log) that the report draws: those of a chiral geometry with a rotatory
    strength above parameters.CHIRAL_ROTATORY_STRENGTH (chiroptics.compute_chirality; the others are
    replaced by a sentence, report_generator.excited_states.chiroptical_note)."""
    chiral = cd.derived.excited_states.chiroptical
    return [s for i, s in enumerate(spectra or []) if s is not None and i < len(chiral) and chiral[i]]


def _not_drawn(cd: ComputedData, section: str) -> list:
    """(log file, reason) of each CD or CPL spectrum computed but not drawn: the reasons of
    report_generator.excited_states.chiroptical_note, in short."""
    spectra = (cd.derived.excited_states.CD_spectrum if section == "cd_spectrum"
               else cd.derived.optimized_excited_states.CPL_spectrum)
    excited = cd.derived.excited_states
    out = []
    for i, spectrum in enumerate(spectra or []):
        if spectrum is None or excited.chiroptical[i] or excited.mirror_distance[i] is None:
            continue
        distance = excited.mirror_distance[i]
        if distance <= CHIRAL_MIRROR_RMSD:
            reason = (f"achiral in this geometry (superimposable on its mirror image within {100 * distance:.2g} "
                      f"pm, below {100 * CHIRAL_MIRROR_RMSD:g} pm)")
        else:
            reason = (f"chiral geometry, but every rotatory strength is below {CHIRAL_ROTATORY_STRENGTH:g} "
                      "(1e-40 erg.esu.cm/G): the spectrum would be flat")
        out.append((cd.metadata.log_files[i], reason))
    return out


def _any(values):
    return any(v is not None and (not hasattr(v, "__len__") or len(v)) for v in (values or []))


def _present(cd: ComputedData, section: str) -> bool:
    """Whether the results of a section exist in ComputedData."""
    d, r = cd.derived, cd.results
    return {
        "molecular_orbitals": lambda: any(getattr(d.wavefunction.MO_analysis.MO_diagrams, s) for s in
                                          ("restricted", "alpha", "beta")),
        "mep": lambda: d.wavefunction.MEP_maps.MEP_voxels is not None,
        "population_analysis": lambda: r.wavefunction.Mulliken_partial_charges is not None,
        "thermochemistry": lambda: _any(r.freq.enthalpy) or _any(r.freq.vibrational_freq),
        "cdft_indices": lambda: r.wavefunction.A is not None or r.wavefunction.I is not None,
        "fukui_functions": lambda: any(f is not None and f.voxels is not None
                                       for f in (d.reactivity.fukui_functions.f_plus,
                                                 d.reactivity.fukui_functions.f_minus,
                                                 d.reactivity.fukui_functions.dual_descriptor)),
        "excited_states": lambda: _any(d.excited_states.ES_densities),
        "absorption_spectrum": lambda: _any(d.excited_states.absorption_spectrum),
        "cd_spectrum": lambda: _any(_chiroptical(cd, d.excited_states.CD_spectrum)),
        "nto": lambda: any(states for states in (d.excited_states.nto_pairs or [])),
        "emission": lambda: _any(d.optimized_excited_states.ES_densities),
        "emission_spectrum": lambda: _any(d.optimized_excited_states.emission_spectrum),
        "cpl_spectrum": lambda: _any(_chiroptical(cd, d.optimized_excited_states.CPL_spectrum)),
        "phosphorescence": lambda: _any(d.optimized_excited_states.phosphorescence),
    }[section]()


def _incomplete_amplitudes(cd: ComputedData):
    """'<log>: states k, ...' of the selected states whose printed X^2 sum to less than
    X_NORM_COMPLETE_THRESHOLD (the criterion of the warning of the report), among the states with a density difference:
    the section is approximate through them only.

    Why only those (Codex review of 5ac4272..b190566, finding F3c, 22/12/2026): a TD refused for want of its orbitals
    (excited_states._td_orbitals) has no density, but its incomplete amplitudes marked the densities of another TD,
    complete and computed, approximate. The norms of every state stay in the JSON (amplitude_norm_printed)."""
    out = []
    es = cd.results.excited_states
    for i, transitions in enumerate(es.et_transitions):
        densities = cd.derived.excited_states.ES_densities[i]
        if not transitions or densities is None:
            continue
        norms = cd.derived.excited_states.amplitude_norms[i]      # excited_states.compute_amplitude_norms
        selected = cd.derived.excited_states.selected_indices[i] or range(len(transitions))
        low = [k + 1 for k in selected if k < len(transitions) and transitions[k]
               and k < len(densities) and densities[k] is not None
               and norms[k] is not None and norms[k] < X_NORM_COMPLETE_THRESHOLD]    # None: no coefficient
        if low:
            out.append(f"{cd.metadata.log_files[i]}: state{'s' if len(low) > 1 else ''} {', '.join(map(str, low))}")
    return out


def _any_dipole(dipoles) -> bool:
    """Whether one state of a log has a transition dipole, i.e. a transition density picture
    (report_generator.excited_states.render_transition_densities draws the states that have one)."""
    return any(d is not None for d in (dipoles or []))


def _printing_limits(cd: ComputedData, compute_flags) -> dict:
    """section -> [(reason, log file)] of the logs whose printing cutoff of the amplitudes makes a part of
    the section approximate (comp_details.excited_states.printing_limits, Thomas Cauchy's rule of 14/12/2026:
    above 1e-3 the density differences, Lambda, d_CT, q_CT and NTO; above 1e-4 the transition densities,
    counted only where their pictures are drawn: picture option on and a transition dipole for one state at
    least, which a log of triplets of a restricted calculation has not). Each is also a warning of the run."""
    out = {}
    limits = cd.comp_details.excited_states.printing_limits
    for i, limit in enumerate(limits or []):
        if limit is None:
            continue
        below = (f"amplitudes {'of weight ' if limit.quantity == 'weight' else ''}below {limit.cutoff:g} not printed"
                 + (f" ({PRINT_EVERY_AMPLITUDE[limit.package]} prints them)" if limit.package in PRINT_EVERY_AMPLITUDE
                    else ""))
        absorption, emission = cd.derived.excited_states, cd.derived.optimized_excited_states
        parts = {
            "excited_states": (absorption.ES_densities[i] is not None, "density differences, Lambda, d_CT and q_CT",
                               compute_flags.draw_ES_EDD_pictures and _any_dipole(absorption.transition_dipoles[i])),
            "nto": (bool(absorption.nto_pairs[i]), "NTO", False),
            "emission": (emission.ES_densities[i] is not None, "emission density difference, Lambda, d_CT and q_CT",
                         compute_flags.draw_optimized_ES_EDD_pictures
                         and _any_dipole(emission.transition_dipoles[i])),
        }
        for section, (present, values, densities_drawn) in parts.items():
            if not present:
                continue
            what = ([values] if limit.values else []) + (["transition densities"]
                                                         if densities_drawn and limit.transition_density else [])
            if not what:
                continue
            reason = f"{' and '.join(what)}: {below}"
            out.setdefault(section, []).append((reason, cd.metadata.log_files[i]))
            messages.warning(f"{cd.metadata.log_files[i]}: {reason}; they are approximate.")
    return out


# Reason of an unavailable section without a mark (nothing in the logs for it)
UNAVAILABLE_REASON = {
    "thermochemistry": "no frequency calculation",
    "excited_states": "no excited state calculation",
    "absorption_spectrum": "no excited state calculation",
    "cd_spectrum": "no excited state with rotatory strengths",
    "nto": "no excited state calculation",
    "emission": "no excited state optimization",
    "emission_spectrum": "no excited state optimization",
    "cpl_spectrum": "no optimized excited state with rotatory strengths",
    "phosphorescence": "no optimized triplet state with spin-orbit coupled sublevels",
    "cdft_indices": "no single point of the cation or the anion",
    "fukui_functions": "no single point of the cation or the anion",
}


def finalize(computed_data: ComputedData, compute_flags, config) -> None:
    """Complete the status of every section (not requested, computed, approximate, unavailable) after the
    computations, without changing the marks already recorded.

    A marked section whose results exist (skipped for one log or some states, computed for the others) gets
    its success beside the marks, unless a mark already says computed or approximate."""
    marks = {}
    for s in computed_data.derived.section_status or []:
        marks.setdefault(s.section, set()).add(s.status)
    incomplete = _incomplete_amplitudes(computed_data)
    printing = _printing_limits(computed_data, compute_flags)
    for section in SECTIONS:
        if section not in marks and not _requested(section, compute_flags, config):
            mark(computed_data, section, "not requested")
        elif _present(computed_data, section):
            # logs printed above the cutoffs of printing_limits, beside the other marks
            for reason, log_file in printing.get(section, []):
                mark(computed_data, section, "approximate", reason, log_file)
            if {"computed", "approximate"} & marks.get(section, set()):
                continue
            # the EDD, Lambda, d_CT and q_CT of a state come from its printed amplitudes (the NTO mark
            # their incomplete states themselves, excited_states.compute_ES_NTO)
            if section == "excited_states" and incomplete:
                mark(computed_data, section, "approximate",
                     "printed excitation amplitudes incomplete (sum of the squared X minus that of the Y below "
                     f"{X_NORM_COMPLETE_THRESHOLD}): " + "; ".join(incomplete))
            elif section not in printing:
                mark(computed_data, section, "computed")
        elif section not in marks:
            not_drawn = _not_drawn(computed_data, section) if section in ("cd_spectrum", "cpl_spectrum") else []
            for log_file, reason in not_drawn:
                mark(computed_data, section, "unavailable", reason, log_file)
            if not not_drawn:
                mark(computed_data, section, "unavailable",
                     UNAVAILABLE_REASON.get(section, "no log file gives what it needs"))
