"""Report section: frequencies (thermochemistry, IR spectrum).

Moved from generate_report.py, unchanged (step 6 of the review, 04/12/2026).
"""

import numpy as np
from pylatex import Section, MultiColumn,Tabular, LongTable
from pylatex.utils import bold, NoEscape, escape_latex
from quchemreport.config.config import Config, OutputInclude
from quchemreport.utility_services.computed_data import ComputedData, reference_first
from quchemreport.utility_services.parameters import (LOW_FREQUENCY_THRESHOLD, SYMMETRY_TOLERANCE,
                                                      THRESHOLD_IR_INTENSITIES)
from quchemreport.utility_services.units import (KCAL_MOL_PER_HARTREE)
from quchemreport.report_generator.layout import (
    CENTERED,
    format_imaginary,
    frequency_scaling,
    imaginary_frequencies,
    optimized_state_name,
)


# km/mol: below this for every mode, the molecule has no IR-active vibration (O2, N2...)
IR_INACTIVE = 0.1


def render_thermo_data(section, computed_data: ComputedData, config: Config) -> bool:
    
    """Table of the thermochemistry of each frequency calculation: imaginary frequencies, zero-point correction, sums of the electronic energy with the zero-point and thermal energies, enthalpy, Gibbs free energy and entropy at the temperature of the calculation.

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    ref_id = computed_data.metadata.ref_log_file_idx
    log_files = computed_data.metadata.log_files
    all_temperatures = computed_data.comp_details.freq.temperature
    all_vibrational_int = computed_data.results.freq.vibrational_int
    all_zero_point_energy = computed_data.results.freq.zero_point_energy
    all_electronic_thermal_energy = computed_data.results.freq.electronic_thermal_energy
    all_enthalpy = computed_data.results.freq.enthalpy
    all_free_energy = computed_data.results.freq.free_energy
    all_entropy = computed_data.results.freq.entropy
    
    isContentAdded = False
    
    # Display reference first if available
    indices = reference_first(len(log_files), ref_id)
    
    # Display thermo data for each logfile when available
    for i in indices:
        
        if all_temperatures[i] != None:
            rtemper = all_temperatures[i]
        else:
            rtemper = []
            
        if all_vibrational_int[i] != None:
            vibrational_int = np.array(all_vibrational_int[i])
        else:
            vibrational_int = []
        
        # TODO : TO CHECK : Unused nb_negatives value
        # if len(vibrational_int) == 0 :
        #     vibrational_int = []
        # else :  
        #     # Print number of negative frequencies   
        #     nb_negatives = np.sum(vibrational_freq < 0, axis=0)
        
        log_file = log_files[i]
        zero_point_energy = all_zero_point_energy[i]
        electronic_thermal_energy = all_electronic_thermal_energy[i]
        enthalpy = all_enthalpy[i]
        free_energy = all_free_energy[i]
        entropy = all_entropy[i]
        
        # Skip if no data to display
        if (
            zero_point_energy == None
            and electronic_thermal_energy == None
            and enthalpy == None
            and free_energy == None
            and entropy == None
        ):
            continue
        
        if (isContentAdded == False):
            isContentAdded = True
        
        with section.create(LongTable("p{0.6\\textwidth} " + CENTERED + "{0.15\\textwidth} " + CENTERED + "{0.15\\textwidth}")) as thermo_data_table :
            # Third column: the values with the frequencies scaled by the factor of the user (F-SCI-5), when given
            th = computed_data.derived.thermochemistry
            factor = th.thermochemistry_scale_factor if th.scaled_zero_point_energy[i] is not None else None

            def scaled(values, text="%.5f Hartrees"):
                value = values[i] if factor is not None else None
                return text % value if value is not None else " "

            thermo_data_table.add_row(["Frequency and Thermochemistry specific results",
                                       "program" if factor is not None else " ",
                                       f"frequencies x {factor:g} (user)" if factor is not None else " "])
            thermo_data_table.add_row([f"Source: {log_file}", " ", " "])
            
            imag = imaginary_frequencies(computed_data.results.freq.vibrational_freq[i])
            if imag:
                thermo_data_table.add_row([bold("Imaginary frequencies (not a minimum)"),
                                           bold(format_imaginary(imag) + " cm-1"), " "])
            
            if (len(vibrational_int) != 0) and (rtemper != "N/A") :
                if zero_point_energy != None:
                    # cclib gives the zero-point correction; the sum uses the electronic energy of
                    # the same log. Excited-state frequencies (freq_es, review finding 1.2,
                    # 03/12/2026): the energy of the optimized excited state, as Gaussian and ORCA
                    # do; it was the ground state at that geometry, E_S0(R_S1) + ZPE: -114.33208
                    # instead of Gaussian's -114.20571 hartree (h2co FREQ_ES1). The thermal sums,
                    # enthalpy and free energy below come from the log and already contain the
                    # excited state. No row when that energy is unknown (compute warned).
                    thermo_data_table.add_row(['Zero-point correction',
                                        "%.5f Hartrees" % zero_point_energy, scaled(th.scaled_zero_point_energy)])
                    # the label names the state (S1, T1...) of an excited-state frequency job
                    label = 'Sum of electronic and zero-point energies'
                    if "freq_es" in (computed_data.comp_details.general.job_type[i] or []):
                        electronic_energy = computed_data.results.wavefunction.optimized_state_energy[i]
                        state = optimized_state_name(computed_data, config, i)
                        if state:
                            label = f"Sum of electronic ({state.split(' (')[0]}) and zero-point energies"
                    else:
                        electronic_energy = computed_data.results.wavefunction.total_molecular_energy[i]
                    if electronic_energy is not None:
                        zpe_s = th.scaled_zero_point_energy[i] if factor is not None else None
                        thermo_data_table.add_row([label,
                                        "%.5f Hartrees" % (electronic_energy + zero_point_energy),
                                        "%.5f Hartrees" % (electronic_energy + zpe_s) if zpe_s is not None else " "])
                if electronic_thermal_energy != None:
                    thermo_data_table.add_row(["Sum of electronic and thermal energies at  %.2f K"  % rtemper, 
                                        "%.5f Hartrees" % electronic_thermal_energy,
                                        scaled(th.scaled_electronic_thermal_energy)])
                if enthalpy != None:
                    thermo_data_table.add_row(["Enthalpy at %.2f K" % rtemper,
                                        "%.5f Hartrees" % enthalpy, scaled(th.scaled_enthalpy)])
                if free_energy != None :
                    thermo_data_table.add_row(["Gibbs free energy at %.2f K" % rtemper,
                                        "%.5f Hartrees" % free_energy, scaled(th.scaled_free_energy)])
                if entropy != None :
                    # cclib entropy in hartree/K -> cal/(mol K)
                    thermo_data_table.add_row(["Entropy at %.2f K" % rtemper,
                                        NoEscape(r"%.3f cal mol$^{-1}$ K$^{-1}$" % (entropy * KCAL_MOL_PER_HARTREE * 1000.0)),
                                        NoEscape(r"%.3f cal mol$^{-1}$ K$^{-1}$" % (th.scaled_entropy[i] * KCAL_MOL_PER_HARTREE * 1000.0))
                                        if factor is not None and th.scaled_entropy[i] is not None else " "])
                thermo_data_table.add_row([" ", " " , " "])
        conventions = thermochemistry_conventions(computed_data, i)
        if conventions:
            section.append(NoEscape(r"{\footnotesize " + escape_latex(conventions) + r"}\\[2mm]"))
        for warning in thermochemistry_warnings(computed_data, i):
            section.append(NoEscape(r"{\footnotesize \textbf{" + escape_latex(warning) + r"}}\\[2mm]"))
    
    return isContentAdded


def thermochemistry_warnings(computed_data: ComputedData, i: int) -> list:
    """Warnings under the thermochemistry table of log i (audit finding F-SCI-5, 18/12/2026;
    data_enrichment.thermochemistry): a geometry more symmetric than the symmetry number the program used, and the
    real frequencies below parameters.LOW_FREQUENCY_THRESHOLD. Nothing is corrected: the values stay those of the log.
    """
    derived = computed_data.derived.thermochemistry
    if computed_data.comp_details.freq.temperature[i] is None:
        return []
    warnings = []
    shift = derived.symmetry_free_energy_shift[i]
    if shift is not None:
        sigma, used = derived.geometry_symmetry_number[i], computed_data.comp_details.freq.rotational_symmetry_number[i]
        warnings.append(f"Symmetry: the geometry has the rotational symmetry number {sigma} (rotations within "
                        f"{SYMMETRY_TOLERANCE} A), the program used {used}: its entropy is too large by R ln({sigma}/{used}) "
                        f"and its free energy too low by {shift * KCAL_MOL_PER_HARTREE:.2f} kcal/mol ({shift:.5f} hartree), "
                        f"not corrected here.")
    low = derived.low_frequencies[i]
    if low:
        listed = ", ".join(f"{f:.1f}" for f in low)
        model = derived.vibrational_entropy_model[i]
        treated = (" (the quasi-RRHO of the program interpolates their entropy towards that of a free rotor)"
                   if model == "QRRHO" else " (treated as harmonic oscillators by the program)" if model == "harmonic"
                   else "")
        warnings.append(f"Real frequencies below {LOW_FREQUENCY_THRESHOLD:g} cm-1: {listed} cm-1. The harmonic entropy "
                        f"of such modes (torsions, hindered rotations) is unreliable{treated}.")
    return warnings


def thermochemistry_conventions(computed_data: ComputedData, i: int) -> str:
    """Sentence under the thermochemistry table of log i: the conventions of its values (audit finding
    F-SCI-5, 18/12/2026; data_enrichment.thermochemistry). Empty without a temperature.

    Why: G and S hold only for the standard state, symmetry number and entropy model the program used,
    and Gaussian and ORCA do not use the same vibrational entropy (harmonic / quasi-RRHO); a free energy
    given to 1e-5 hartree without them invites comparisons that do not hold (with another program, or
    with a value at 1 mol/L).
    """
    freq = computed_data.comp_details.freq
    derived = computed_data.derived.thermochemistry
    temperature = freq.temperature[i]
    if temperature is None:
        return ""
    pressure = freq.pressure[i]
    state = f"ideal gas at {temperature:.2f} K" + (f" and {pressure:.2f} atm" if pressure is not None else "")
    model = derived.vibrational_entropy_model[i]
    if model == "harmonic":
        vibrations = "harmonic oscillator for every mode"
    elif model == "QRRHO":
        reference = freq.vibrational_entropy_reference_frequency[i]
        vibrations = ("vibrational entropy from the quasi-RRHO model of Grimme (Chem. Eur. J. 2012, 18, 9955"
                      + (f", reference frequency {reference:g} cm-1" if reference is not None else "") + ")")
    else:
        vibrations = "model of the vibrational entropy not stated in the log"
    sentence = f"Conventions of the program: {state}, rigid rotor, {vibrations}"
    sigma = freq.rotational_symmetry_number[i]
    group = freq.point_group[i]
    if sigma is not None:
        sentence += f"; rotational symmetry number {sigma}"
        if group:
            sentence += f" (point group {group[0].upper() + group[1:]} found by the program)"
    # the frequency scale factors the program applied (F-SCI-5, 19/12/2026; "frequencies not scaled" until then, true
    # for every log of tests/data but not for Gaussian Freq=ReadIsotopes or ORCA ScalFreq)
    sentence += "; " + frequency_scaling(freq.thermochemistry_frequency_scale_factor[i], freq.vibfreqs_scale_factor[i]) + "."
    # Third column: the factor of the user (F-SCI-5 commit C), or why it is not applied to this log (rule (i))
    factor = derived.thermochemistry_scale_factor
    if factor is not None and derived.scaled_zero_point_energy[i] is not None:
        sentence += (f" Third column: frequencies multiplied by {factor:g}, a factor given by the user (its value and source are"
                     f" not checked by QuChemReport); only the vibrational part of the values of the program is recomputed,"
                     f" the energies as harmonic oscillators")
        if derived.entropy_not_scaled[i] is not None:
            sentence += f"; entropy and free energy not recomputed: {derived.entropy_not_scaled[i]}."
        elif model == "QRRHO":
            sentence += (", the entropy with the quasi-RRHO of the program (moment B_av of the slow modes: the mean moment"
                         " of inertia of the molecule, which reproduces the values of ORCA).")
        else:
            sentence += ", the entropy too."
    elif factor is not None and derived.scale_factor_not_applied[i] is not None:
        sentence += f" Scale factor of the user ({factor:g}) not applied: {derived.scale_factor_not_applied[i]}."
    correction = derived.solution_standard_state_correction[i]
    if correction is not None:
        sentence += (f" In the implicit solvent, the free energy is that of the gas standard state (the program adds"
                     f" the solvation of the SCF only); for a solution at 1 mol/L, add RT ln(cRT/P) ="
                     f" {correction * KCAL_MOL_PER_HARTREE:.2f} kcal/mol ({correction:.5f} hartree), not added here.")
    return sentence


def render_IR_spectrum(section, computed_data: ComputedData):
    
    """Table of the IR vibrations more intense than THRESHOLD_IR_INTENSITIES (km/mol): frequency, intensity, symmetry.

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    ref_id = computed_data.metadata.ref_log_file_idx
    log_files = computed_data.metadata.log_files
    all_vibrational_int = computed_data.results.freq.vibrational_int
    all_vibrational_freq = computed_data.results.freq.vibrational_freq
    all_vibrational_sym = computed_data.results.freq.vibrational_sym
    
    isContentAdded = False
    
    # Display reference first if available
    indices = reference_first(len(log_files), ref_id)
    
    # Display thermo data for each logfile when available
    for i in indices:
        
        if all_vibrational_int[i] != None:
            vibrational_int = np.array(all_vibrational_int[i])
        else:
            vibrational_int = []
            
        if all_vibrational_freq[i] != None:
            vibrational_freq = np.array(all_vibrational_freq[i])
        else:
            vibrational_freq = []   
            
        if all_vibrational_sym[i] != None:
            vibrational_sym = np.array(all_vibrational_sym[i])
        else:
            vibrational_sym = np.array(["N/A" for _ in range(len(vibrational_int))])
            
        log_file = log_files[i]
        if len(vibrational_freq) == 0 or len(vibrational_int) != len(vibrational_freq):
            continue
        # Frequencies scaled by the program (ORCA ScalFreq; F-SCI-5, 19/12/2026): said under the table, nothing when not
        # scaled (Gaussian prints them unscaled whatever the factor of its thermochemistry)
        printed = computed_data.comp_details.freq.vibfreqs_scale_factor[i]
        scaling = ("" if printed == 1.0 else " Frequency scale factor not printed by the program." if printed is None
                   else f" Frequencies scaled by {printed:g} by the program.")
        isContentAdded = True
        all_freq, all_int = vibrational_freq, vibrational_int
        vib_filter = vibrational_int > THRESHOLD_IR_INTENSITIES
        vib_order = np.argsort(vibrational_freq[vib_filter])[::-1]
        vibrational_int = vibrational_int[vib_filter][vib_order]
        vibrational_freq = vibrational_freq[vib_filter][vib_order]
        vibrational_sym = vibrational_sym[vib_filter][vib_order] if len(vibrational_sym) == len(all_freq) else []

        if len(vibrational_freq) == 0:
            # No intense vibration: say so instead of leaving the section silent (O2, 26/11/2026:
            # IR-inactive, the report showed nothing at all)
            freqs = ", ".join("%d" % f for f in sorted(all_freq, reverse=True)[:6])
            if np.max(all_int) < IR_INACTIVE:
                text = (f"No IR-active vibration (all intensities below {IR_INACTIVE} km/mol). "
                        f"Vibrations: {freqs}{', ...' if len(all_freq) > 6 else ''} cm$^{{-1}}$.")
            else:
                k = int(np.argmax(all_int))
                text = (f"No vibration more intense than {THRESHOLD_IR_INTENSITIES:.0f} km/mol; the most intense: "
                        f"{all_freq[k]:.0f} cm$^{{-1}}$ ({all_int[k]:.1f} km/mol).")
            section.append(NoEscape(text + escape_latex(scaling) + f" (Source: {escape_latex(log_file)})"))
            continue

        # The symmetry column only when the program gives it (ORCA: none)
        has_sym = any(str(x) not in ("N/A", "", "None") for x in vibrational_sym)
        # Wavenumbers scaled by the factor of the user (F-SCI-5): a column beside those of the program
        ir_factor = computed_data.derived.thermochemistry.IR_scale_factor
        scaled_all = computed_data.derived.thermochemistry.scaled_frequencies[i]
        scaled_freq = (np.array(scaled_all)[vib_filter][vib_order]
                       if ir_factor is not None and scaled_all is not None else None)
        section.append(NoEscape(r'\begin{center}'))
        with section.create(Tabular('r' + ('r' if scaled_freq is not None else '') + 'c' + ('c' if has_sym else ''))) as ir_spectrum_table:
            ncol = 2 + has_sym + (scaled_freq is not None)
            ir_spectrum_table.add_row([MultiColumn(ncol, align='c', data=NoEscape(
                f"Table. Most intense (> {THRESHOLD_IR_INTENSITIES:.0f} km/mol) vibrations."))])
            ir_spectrum_table.add_row([MultiColumn(ncol, align='c', data=f"Source: {log_file}")])
            if scaling:
                ir_spectrum_table.add_row([MultiColumn(ncol, align='c', data=scaling.strip())])
            ir_spectrum_table.add_hline()
            ir_spectrum_table.add_row([NoEscape(r"Wavenumber (cm$^{-1}$)")]
                                      + ([NoEscape(rf"$\times$ {ir_factor:g} (user)")] if scaled_freq is not None else [])
                                      + ["Intensity (km/mol)"] + (["Symmetry"] if has_sym else []))
            ir_spectrum_table.add_hline()
            for k in range(len(vibrational_freq)):
                ir_spectrum_table.add_row(["%d" % vibrational_freq[k]]
                                          + (["%d" % scaled_freq[k]] if scaled_freq is not None else [])
                                          + ["%d" % vibrational_int[k]] + ([vibrational_sym[k]] if has_sym else []))
            ir_spectrum_table.add_hline()
        section.append(NoEscape(r'\end{center}'))
        if scaled_freq is not None:
            section.append(NoEscape(r"{\footnotesize " + escape_latex(
                f"Second column: wavenumbers multiplied by {ir_factor:g}, a factor given by the user (its value and source are"
                f" not checked by QuChemReport).") + r"}\\[2mm]"))
        elif ir_factor is not None and computed_data.derived.thermochemistry.IR_scale_factor_not_applied[i] is not None:
            section.append(NoEscape(r"{\footnotesize " + escape_latex(
                f"Scale factor of the user ({ir_factor:g}) not applied: "
                f"{computed_data.derived.thermochemistry.IR_scale_factor_not_applied[i]}.") + r"}\\[2mm]"))

    return isContentAdded


def fill_frequencies_section(doc, computed_data: ComputedData, config_output: OutputInclude, config: Config):
    
    """Frequencies section: thermochemistry and IR data."""
    section = Section('FREQUENCIES')
    
    added_thermo_data = False
    added_IR_spectrum = False
        
    # Render thermo data for each log file when available (reference first)
    if config_output.frequencies.thermo_data:
        added_thermo_data = render_thermo_data(section, computed_data, config)
    
    # Render IR spectrum for each log file when available (reference first)
    if config_output.frequencies.IR_spectrum:
        added_IR_spectrum = render_IR_spectrum(section, computed_data)

    if (
        added_thermo_data
        or added_IR_spectrum
    ):
        doc.append(section)
