"""Report section: optimized excited states (vertical emission, emission and CPL spectra,
phosphorescence, density differences at the excited-state geometry).

Moved from generate_report.py, unchanged (step 6 of the review, 04/12/2026).
"""

from typing import Optional, Sequence

from pylatex import Document, Section, MultiColumn, LongTable, Tabular
from pylatex.base_classes import Container
from pylatex.utils import NoEscape, escape_latex
from quchemreport.utility_services.picture_manifest import PictureManifest
from quchemreport.config.config import Config, OutputInclude
from quchemreport.utility_services.computed_data import ComputedData, RelaxedState, config_logfile
from quchemreport.utility_services.settings import SurfaceColors
from quchemreport.utility_services.units import EV_PER_CM1, NM_PER_CM, RADIATIVE_RATE_PER_F_CM1_SQUARED
from quchemreport.utility_services.naming import (cpl_spectrum_picture, edd_picture, emitting_state_index,
                                                  emission_spectrum_picture,
                                                  phosphorescence_spectrum_picture, second_view,
                                                  state_caption, state_name)
from quchemreport.report_generator.excited_states import (
    ABSORPTION_BANDS_SOURCE,
    CD_BANDS_SOURCE,
    cd_gauge_sentence,
    cpl_disagreement_sentence,
    tda_chiroptics_logs,
    tda_chiroptics_note,
    chiroptical_note,
    fwhm_text,
    incomplete_amplitudes_warning,
    render_excited_state_transitions_table,
    render_soc_couplings,
    render_transition_densities)
from quchemreport.report_generator.layout import (CENTERED, color_of, figure_grid, figure_one_col, isovalue_label,
                                                  isovalue_rule_text)


def render_phosphorescence(section, output_dir, computed_data: ComputedData, layout, *, pictures: PictureManifest):
    """Phosphorescence of the optimized triplets with SOC
    (data_enrichment.optimized_excited_states.compute_phosphorescence): table of the sublevels
    (energy, wavelength, oscillator strength, radiative rate), mean radiative rate and radiative
    lifetime, spectrum, and the spin-orbit couplings at the optimized geometry.

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    added = False
    data = computed_data.derived.optimized_excited_states.phosphorescence
    for log_idx, phospho in enumerate(data):
        if not phospho:
            continue
        log_file = computed_data.metadata.log_files[log_idx]
        with section.create(LongTable("p{0.14\\textwidth}" + "".join(CENTERED + f"{{{w}\\textwidth}}" for w in (0.12, 0.1, 0.14, 0.14)))) as table:
            table.add_row([MultiColumn(5, align=NoEscape('p{0.72\\textwidth}'), data=NoEscape(
                f"Table. Phosphorescence from the sublevels of {phospho.state} at its optimized "
                "geometry (vertical emission, spin-orbit coupled states). Radiative rates "
                f"$k_r = {RADIATIVE_RATE_PER_F_CM1_SQUARED:.4f}\\,f\\,\\tilde\\nu^2$ s$^{{-1}}$, "
                r"$\tilde\nu$ in cm$^{-1}$: Strickler and Berg, J. Chem. Phys. 1962, 37, 814, "
                r"doi:10.1063/1.1733166, eq. 1 for a narrow band, with the refractive index $n = 1$ "
                r"(vacuum; in a medium of index $n$ the rate is $n^2$ times larger). "
                f"Source: {escape_latex(log_file)}"))])
            table.add_hline()
            table.add_row(["Sublevel", NoEscape(r"cm$^{-1}$"), "nm", "f", NoEscape(r"$k_r$ (s$^{-1}$)")])
            table.add_hline()
            for k, sub in enumerate(phospho.sublevels, 1):
                table.add_row([f"{phospho.state} ({k})", f"{sub.energy:.0f}", f"{NM_PER_CM / sub.energy:.0f}",
                               f"{sub.fosc:.2e}", f"{sub.k_r:.3g}"])
            table.add_hline()
            lifetime = phospho.lifetime
            table.add_row([MultiColumn(5, align=NoEscape('p{0.72\\textwidth}'), data=NoEscape(
                f"Mean radiative rate (sublevels in thermal equilibrium): {phospho.k_r:.3g} s$^{{-1}}$; "
                + (f"radiative lifetime {lifetime * 1e3:.3g} ms" if lifetime else "no radiative decay")))])
        picture = phosphorescence_spectrum_picture(log_idx)
        if pictures.drawn(picture):
            figure_one_col(section, picture, taillePng="10cm", caption=(
                f"Calculated phosphorescence spectrum: one Gaussian band (FWHM = {fwhm_text(computed_data)}) per sublevel "
                "of the triplet, weighted by its oscillator strength." + EMISSION_CURVE_TRIPLET + ABSORPTION_BANDS_SOURCE),
                output_dir=output_dir)
        render_soc_couplings(section, output_dir, computed_data, log_idx, layout, pictures=pictures)
        added = True
    return added


def render_optimized_ES_transitions(section, computed_data: ComputedData, layout, config: Config):
    """Table of the emitting state of every optimized excited state.

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    log_files = computed_data.metadata.log_files
    job_types = computed_data.comp_details.general.job_type

    isContentAdded = False

    for i, _ in enumerate(log_files):
        if job_types[i] == None or not {"opt_es", "td_es"} & set(job_types[i]):
            continue
        # a td_es log when it gives the vertical emission of the report (relaxed_states.emission_log)
        if "opt_es" not in job_types[i] and log_files[i] not in {
                s.emission_log_file for s in computed_data.derived.optimized_excited_states.relaxed_states or []}:
            continue

        emi_state = config_logfile(config, computed_data, i).excited_state_number
        et_energies = computed_data.results.excited_states.et_energies[i]
        indices = emitting_state_index(emi_state, len(et_energies)) if et_energies is not None else None
        if indices is None:        # said once by conformity.check_emitting_states (step 11.3)
            continue
        
        content_added = render_excited_state_transitions_table(
            section,
            computed_data,
            log_idx=i,
            indices=[indices],
            is_optimized=True,
            layout=layout
        )
        
        if (
            isContentAdded == False
            and content_added
        ):
            isContentAdded = True
            
    return isContentAdded


def relaxed_states_note(states) -> str:
    """Definitions under the table of the relaxed states, with the frequency scale factors of the zero-point energies of the
    0-0 energies (F-SCI-5, 19/12/2026: "not scaled" until then, true for every log of tests/data; Gaussian Freq=ReadIsotopes
    and ORCA ScalFreq scale them)."""
    scaled = [s for s in states if s.zero_zero_scale_factors not in (None, (1.0, 1.0))]
    if not scaled:
        zpe = "not scaled"
    else:
        def factor(value):
            return "not printed" if value is None else f"{value:g}"
        zpe = "frequency scale factors of the programs: " + "; ".join(
            f"{s.state}, {factor(s.zero_zero_scale_factors[0])} for the ground state and {factor(s.zero_zero_scale_factors[1])} "
            f"for {s.state}" for s in scaled)
    return (r"Adiabatic: energy of the excited state at its own optimized geometry minus the energy of the ground "
            r"state at its geometry. 0{-}0: adiabatic energy plus the difference of the harmonic zero{-}point "
            rf"energies ({zpe}). Stokes shift: vertical absorption minus vertical emission, without "
            r"vibronic structure.")
RATE_NOTE = (rf" Fluorescence rate $k_r = {RADIATIVE_RATE_PER_F_CM1_SQUARED:.4f}\,f\,\tilde\nu^2$ s$^{{-1}}$ (vertical emission, "
             r"refractive index 1: $n^2$ times larger in a medium of index $n$), radiative lifetime $\tau_r = 1/k_r$. The measured "
             r"lifetime is the fluorescence quantum yield times $\tau_r$.")
NOT_GIVEN = "--"


def _rate_text(k_r):
    """3.0 x 10^5: two significant digits (relaxed_states: f is printed with few decimals)."""
    mantissa, exponent = f"{k_r:.1e}".split("e")
    return NoEscape(rf"{mantissa} $\times$ 10$^{{{int(exponent)}}}$")


def _lifetime_text(seconds):
    """Two significant digits, in the unit that gives a number above 1 (ps to s)."""
    for unit, size in (("s", 1.0), ("ms", 1e-3), (r"$\mu$s", 1e-6), ("ns", 1e-9), ("ps", 1e-12)):
        if seconds >= size or unit == "ps":
            value = float(f"{seconds / size:.1e}")
            return NoEscape(f"{value:.0f} {unit}" if value >= 10 else f"{value:.1f} {unit}")


def _ev_and_nm(energy):
    return NoEscape(NOT_GIVEN) if energy is None else f"{energy:.3f} ({NM_PER_CM * EV_PER_CM1 / energy:.0f} nm)"


# Solvent models of the table: in the column, in the note (relaxed_states)
SOLVENT_MODELS = {"linear response": ("LR", "linear response"), "cLR": ("cLR", "Corrected linear response (cLR)"),
                  "external iteration": ("ext. it.", "External iteration (ext. it.)")}


def _medium(solvent: Optional[str], short: bool) -> str:
    """Medium of a row as the table writes it: "gas phase", the name of the solvent (short), or its full description
    (scanlog.solvent_description: model and dielectric constant), needed when two media have the same solvent name."""
    if solvent is None or solvent.endswith("(gas phase)"):
        return "gas phase"
    return solvent.split(" (")[0] if short else solvent


def _row_labels(states: Sequence[RelaxedState]) -> list[str]:
    """Text of the Solvent column of each row: the scheme of the solvent (LR, cLR, ext. it.), preceded by the medium
    when the rows are in several media.

    Why (Codex review of 20/12/2026, finding B1 of the review of role E): with the energy zero chosen per medium (decision
    D5), one report can hold an excited state in the gas phase and one in a solvent; the column gave the scheme only,
    and a gas-phase row (no scheme) made the table fail (KeyError) as soon as a solvated row was there. Two solvated
    rows in two solvents also looked alike."""
    media = {s.solvent for s in states}
    short = len({_medium(m, True) for m in media}) == len(media)
    labels = []
    for s in states:
        scheme = SOLVENT_MODELS[s.solvent_model][0] if s.solvent_model else ""
        medium = _medium(s.solvent, short) if len(media) > 1 else ""
        labels.append(", ".join(part for part in (medium, scheme) if part))
    return labels


def _regime_sentence(states) -> str:
    """Solvent of the energies of the table: which are in equilibrium (relaxed_states)."""
    models = {s.solvent_model for s in states} - {None}
    if not models:
        return ""
    specific = models - {"linear response"}
    states = [s for s in states if s.solvent_model == "linear response"]
    parts = []
    for name, values in (("vertical absorption", [(s.state, s.absorption_regime) for s in states if s.vertical_absorption]),
                         ("vertical emission", [(s.state, s.emission_regime) for s in states])):
        regimes = {}
        for state, regime in values:
            regimes.setdefault(regime or "a regime that the log does not print", []).append(state)
        parts += [f"{name} in {regime}" + (f" ({', '.join(names)})" if len(regimes) > 1 else "")
                  for regime, names in regimes.items()]
    text = (" Implicit solvent, linear response (LR): adiabatic and 0-0 energies in equilibrium, " + ", ".join(parts)
            + " (non-equilibrium: only the electrons of the solvent follow a vertical transition).")
    if specific:
        text += (" " + " and ".join(SOLVENT_MODELS[m][1] for m in sorted(specific)) + ": the solvent responds to the density of the "
                 "state; emission towards the ground state in the solvent frozen by the excited state.")
    return text


def render_relaxed_states(section: Container, computed_data: ComputedData) -> bool:
    """Table of the adiabatic, 0-0 and vertical energies of the optimized excited states, the reasons of the missing ones,
    and the adiabatic S1 - T1 energy (data_enrichment.relaxed_states; audit finding F-SCI-6, 17/12/2026).

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    derived = computed_data.derived.optimized_excited_states
    if not derived.relaxed_states:
        return False
    section.append(NoEscape(r'\begin{center}\footnotesize'))
    labels = _row_labels(derived.relaxed_states)
    solvated = any(labels)
    with section.create(Tabular("l " + ("l " if solvated else "") + "c c c c c c c")) as table:
        table.add_row([MultiColumn(9 if solvated else 8, align='l', data="Table. Relaxed excited states: energies (eV) and fluorescence.")])
        table.add_hline()
        table.add_row(["State"] + (["Solvent"] if solvated else []) + ["Vertical absorption", "Adiabatic", "0-0", "Vertical emission", "Stokes shift",
                       NoEscape(r"$k_r$ (s$^{-1}$)"), NoEscape(r"$\tau_r$")])
        table.add_hline()
        for s, label in zip(derived.relaxed_states, labels):
            stokes = (NoEscape(NOT_GIVEN) if s.stokes_shift is None
                      else NoEscape(f"{s.stokes_shift:.3f} ({s.stokes_shift / EV_PER_CM1:.0f} cm$^{{-1}}$)"))
            table.add_row([s.state] + ([label] if solvated else [])
                          + [_ev_and_nm(s.vertical_absorption),
                           NoEscape(NOT_GIVEN) if s.adiabatic is None else f"{s.adiabatic:.3f}",
                           _ev_and_nm(s.zero_zero), _ev_and_nm(s.vertical_emission), stokes,
                           NoEscape(NOT_GIVEN) if s.k_r is None else _rate_text(s.k_r),
                           NoEscape(NOT_GIVEN) if s.lifetime is None else _lifetime_text(s.lifetime)])
        table.add_hline()
    section.append(NoEscape(r'\end{center}'))
    note = (relaxed_states_note(derived.relaxed_states) + escape_latex(_regime_sentence(derived.relaxed_states))
            + (RATE_NOTE if any(s.k_r is not None for s in derived.relaxed_states) else ""))
    if derived.s1_t1_gap is not None:
        note += rf" Adiabatic S1{{-}}T1 energy difference: {derived.s1_t1_gap:.3f} eV."
    names = {"adiabatic": "adiabatic energy", "vertical_absorption": "vertical absorption", "zero_zero": "0-0 energy",
             "vertical_emission": "vertical emission", "stokes_shift": "Stokes shift", "k_r": "fluorescence rate"}
    missing = {}
    several = len(set(labels)) > 1
    for s, label in zip(derived.relaxed_states, labels):
        # one reason per state when the 0-0 energy is missing for want of the adiabatic energy
        for key, reason in s.reasons.items():
            name = s.state + (f" ({label})" if several and label else "")
            missing.setdefault((name, reason), []).append(names[key])
    if missing:
        note += " Not given: " + escape_latex("; ".join(f"{state}, {' and '.join(keys)}: {reason}"
                                                         for (state, reason), keys in missing.items())) + "."
    section.append(NoEscape(r'\noindent{\footnotesize ' + note + r'\par}\medskip'))
    return True


# What the emission and CPL curves are (spectrum_plots.plot_emission; Thomas Cauchy, 17/12/2026)
EMISSION_CURVE = (" The curve is the molar coefficient of stimulated emission, equal to the absorption coefficient of the same "
                  "transition: a measured emission spectrum is converted to it with its quantum yield and lifetime (Sperber et "
                  "al., Opt. Quantum Electron. 1988, 20, 395, doi:10.1007/bf00632467, eq. 1).")
EMISSION_CURVE_TRIPLET = (" The curve is the molar coefficient of stimulated emission of the triplet: the mean of the bands of its "
                          "sublevels, in thermal equilibrium as for the radiative rate.")
CPL_CURVE = (" The curve is the difference of the molar coefficients of stimulated emission of left and right circularly "
             "polarized light; divided by the emission spectrum, it gives g.")


def render_optimized_ES_emission_spectrum(section, output_dir, computed_data: ComputedData, layout, *,
                                          pictures: PictureManifest):
    
    """Emission spectrum pictures.

    Parameters
    ----------
    section : pylatex Section
    output_dir : str
        Folder of the pictures (with the final separator).
    computed_data : ComputedData
    layout : str
        full or minimal (output.layout): the form of the report only; its content follows output.include.


    Returns
    -------
    bool
        Whether something was added to the section.
    """
    log_files = computed_data.metadata.log_files
    job_types = computed_data.comp_details.general.job_type
    
    isContentAdded = False
    
    for log_idx,_ in enumerate(log_files):
        
        jobs = job_types[log_idx]
        
        if not any("_es" in jb for jb in jobs):
            continue
        
        # UV visible Emission plots
        imgNamePng = emission_spectrum_picture(log_idx)
        if not pictures.drawn(imgNamePng):
            continue
        
        figure_one_col(section, imgNamePng, taillePng="10cm", 
            caption=(f"Calculated UV-visible emission spectrum with a Gaussian broadening (FWHM = {fwhm_text(computed_data)})."
                     + EMISSION_CURVE + ABSORPTION_BANDS_SOURCE + f" (Source: {log_files[log_idx]})"), output_dir=output_dir)
        
        if (isContentAdded == False):
            isContentAdded = True
    
    return isContentAdded


def render_optimized_ES_CPL_spectrum(section, output_dir, computed_data: ComputedData, layout, *,
                                     pictures: PictureManifest):
    
    """CPL spectrum pictures.

    Parameters
    ----------
    section : pylatex Section
    output_dir : str
        Folder of the pictures (with the final separator).
    computed_data : ComputedData
    layout : str
        full or minimal (output.layout): the form of the report only; its content follows output.include.


    Returns
    -------
    bool
        Whether something was added to the section.
    """
    log_files = computed_data.metadata.log_files
    job_types = computed_data.comp_details.general.job_type
    
    isContentAdded = False
    
    for log_idx,_ in enumerate(log_files):
        
        jobs = job_types[log_idx]
        
        if not any("_es" in jb for jb in jobs):
            continue
    
        imgNamePng = cpl_spectrum_picture(log_idx)
        if not pictures.drawn(imgNamePng):
            if computed_data.derived.optimized_excited_states.CPL_spectrum[log_idx] is not None:
                note = chiroptical_note(computed_data, log_idx, "circularly polarized luminescence",
                                        log_files[log_idx])
                if note:
                    section.append(note)
                    isContentAdded = True
            continue
        
        figure_one_col(section, imgNamePng, taillePng="10cm", 
            caption=f"Calculated circularly polarized luminescence spectrum with a Gaussian broadening (FWHM = {fwhm_text(computed_data)})."
                    + CPL_CURVE + CD_BANDS_SOURCE + cd_gauge_sentence(computed_data, log_idx)
                    + cpl_disagreement_sentence(computed_data, log_idx)
        , output_dir=output_dir)
        
        if (isContentAdded == False):
            isContentAdded = True
    
    return isContentAdded


def render_optimized_ES_EDD(section: Container, output_dir: str, computed_data: ComputedData, config: Config,
                            layout: str, *, colors: SurfaceColors, pictures: PictureManifest) -> bool:
    """Density difference pictures of the emitting states.

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    log_files = computed_data.metadata.log_files
    job_types = computed_data.comp_details.general.job_type
    
    isContentAdded = False
    
    cells = []
    for log_idx,log_file in enumerate(log_files):
        
        jobs = job_types[log_idx]
        
        if not any("_es" in jb for jb in jobs):
            continue
        
        emi_state = config_logfile(config, computed_data, log_idx).excited_state_number
        et_sym = computed_data.results.excited_states.et_sym[log_idx]
        emi_index = emitting_state_index(emi_state, len(et_sym)) if et_sym is not None else None
        if emi_index is None:
            continue
        state = state_caption(et_sym, emi_index)
        
        # figure with EDD for emission (named by output_optimized_ES_EDD)
        imgNamePng = edd_picture(log_idx, state_name(et_sym, emi_index), emission=True)
        pngs = pictures.views(imgNamePng)
        if not pngs:
            continue
        cells.append((pngs, escape_latex(f"{state} ({log_file})") + isovalue_label(imgNamePng, pictures)))

    # One grid for all the optimized states (one figure per state before)
    if cells:
        two_views = any(len(pngs) == 2 for pngs, _ in cells)
        figure_grid(section, cells, 1 if two_views else 2, max_width=None if two_views else 0.4,
                    escapeCaption=False, caption=escape_latex(
                    "Electron density difference of the excited states at their optimized geometry"
                    + (", from two points of view" if two_views else "")
                    # Drawn for the emission (output_optimized_ES_EDD: ground minus excited
                    # state density, 27/11/2026): the positive surface is where the electron goes
                    # back to, the reverse of the absorption EDD at the same geometry.
                    + f", drawn for the emission (excited state to ground state). "
                    f"{color_of('EDD', 'positive', capital=True, colors=colors)}: region the electron returns to in the emission; "
                    f"{color_of('EDD', 'negative', colors=colors)}: region it leaves (the reverse of the absorption pictures). ")
                    + isovalue_rule_text("EDD", pictures), output_dir=output_dir)
        isContentAdded = True

    # States whose printed amplitudes are incomplete, then the transition density of each
    # emitting state (the transition of the emission)
    if isContentAdded:
        for log_idx, log_file in enumerate(log_files):
            if not any("_es" in jb for jb in (job_types[log_idx] or [])):
                continue
            emi_state = config_logfile(config, computed_data, log_idx).excited_state_number
            transitions = computed_data.results.excited_states.et_transitions[log_idx]
            emi_index = emitting_state_index(emi_state, len(transitions or []))
            if emi_index is not None:
                incomplete_amplitudes_warning(section, computed_data, log_idx, [emi_index],
                                              f"the emission density difference ({log_file}) is approximate")

    for log_idx, log_file in enumerate(log_files):
        if not any("_es" in jb for jb in (job_types[log_idx] or [])):
            continue
        tdms = computed_data.derived.optimized_excited_states.transition_dipoles[log_idx]
        if render_transition_densities(section, output_dir, computed_data, log_idx, tdms, log_file,
                                       emission=True, colors=colors, pictures=pictures):
            isContentAdded = True

    return isContentAdded    


def fill_optimized_excited_states_section(doc: Document, output_dir: str, computed_data: ComputedData, layout: str,
                                          config: Config, config_output: OutputInclude, *,
                                          colors: SurfaceColors, pictures: PictureManifest) -> None:
    
    """Optimized excited states section: emitting state, emission and CPL spectra, density differences."""
    section = Section('OPTIMIZED EXCITED STATES')
    
    added_optimized_ES_transitions = False
    added_optimized_ES_emission_spectrum = False
    added_optimized_ES_CPL_spectrum = False
    added_optimized_ES_EDD = False
    
    # Render optimized excited states transition for each available TD logfile
    if config_output.optimized_excited_states.transitions:
        added_optimized_ES_transitions = render_optimized_ES_transitions(section, computed_data, layout, config)
        added_optimized_ES_transitions = render_relaxed_states(section, computed_data) or added_optimized_ES_transitions
        
    # Render optimized excited states Emission Spectrum for each available TD logfile
    if config_output.optimized_excited_states.emission_spectrum:
        added_optimized_ES_emission_spectrum = render_optimized_ES_emission_spectrum(section, output_dir, computed_data, layout,
                                                                                      pictures=pictures)
        # Phosphorescence of the optimized triplets with SOC (ORCA dosoc)
        added_optimized_ES_emission_spectrum = render_phosphorescence(
            section, output_dir, computed_data, layout, pictures=pictures) or added_optimized_ES_emission_spectrum
        
    # Render optimized excited states CPL Spectrum for each available TD logfile
    if config_output.optimized_excited_states.CPL_spectrum:
        added_optimized_ES_CPL_spectrum = render_optimized_ES_CPL_spectrum(section, output_dir, computed_data, layout,
                                                                            pictures=pictures)
        # The Tamm-Dancoff paragraph, when no CD of such a log is drawn in the excited states section, where it
        # goes otherwise (excited_states.fill_excited_states_section; F-SCI-3, 15/12/2026)
        logs = tda_chiroptics_logs(computed_data, pictures)
        if logs and not any(cd for _, _, cd in logs) and added_optimized_ES_CPL_spectrum:
            section.append(tda_chiroptics_note(logs))
        
    # Render optimized excited states EDD for each available TD logfile
    if config_output.optimized_excited_states.electron_density_difference:
        added_optimized_ES_EDD = render_optimized_ES_EDD(section, output_dir, computed_data, config, layout, colors=colors,
                                                         pictures=pictures)
    
    if (
        added_optimized_ES_transitions
        or added_optimized_ES_emission_spectrum
        or added_optimized_ES_CPL_spectrum
        or added_optimized_ES_EDD
    ):
        doc.append(section)
