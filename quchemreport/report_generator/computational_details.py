"""Report section: computational details (program, method, basis set, solvent, criteria of each log).

Moved from generate_report.py, unchanged (step 6 of the review, 04/12/2026).
"""

from pylatex import Section, MultiColumn,Tabular, LongTable
from pylatex.utils import italic, NoEscape, escape_latex
from quchemreport.config.config import TESTED_PROGRAMS
from quchemreport.utility_services.computed_data import ComputedData, reference_first
from quchemreport.utility_services.log_data import functional_label, program_version_label
from quchemreport.utility_services.naming import states_summary
from quchemreport.report_generator.layout import (CENTERED, RAGGED,
                                                  render_grouped_values_with_logs)


def program_label(package, version):
    """Program and version as chemists write them: 'Gaussian 09, revision D.01' (cclib
    package_version '2009+D.01'), 'ORCA 6.1.0' ('6.1.0.post0'); a program outside
    config.TESTED_PROGRAMS gets '(not tested with QuChemReport)' (08/12/2026). The program and
    version part is log_data.program_version_label (moved there on 12/12/2026)."""
    label = program_version_label(package, version)
    if label is None:
        return None
    untested = "" if str(package).lower() in TESTED_PROGRAMS else " (not tested with QuChemReport)"
    return label + untested


# Columns of the geometry convergence criteria (cclib geovalues / geotargets) by program
GEOMETRY_CRITERIA = {
    "gaussian": ["Max force", "RMS force", "Max displ.", "RMS displ."],
    "gamess": ["Max force", "RMS force"],
}


# Names of cclib methods as the report writes them (Gaussian CCSD(T) is "CCSD-T" in cclib, ORCA "CCSD(T)")
METHOD_NAMES = {"CCSD-T": "CCSD(T)"}


def method_label(method, functional):
    """Computational method as the report writes it (Thomas Cauchy, 14/12/2026, audit F-SCI-2).

    cclib gives the last method it reads: "MP2" for a double hybrid (methods DFT, MP2), "CCSD-T" for the
    CCSD(T) of Gaussian, "DFT" without a functional when the functional is not read, and scanlog writes "N/A"
    when cclib gives no method. The report writes "DFT (double hybrid)", "CCSD(T)", "DFT (functional not
    read)" and "not read" (a log file alone whose level of theory is not read: scanlog.process_logfile).

    Parameters
    ----------
    method : str or None
        comp_details.general.last_theory of the log.
    functional : str or None
        Its functional (None without one).
    """
    if method in (None, "N/A"):
        return "not read"
    if functional is not None and method == "MP2":
        return "DFT (double hybrid)"
    if functional is None and method == "DFT":
        return "DFT (functional not read)"
    return METHOD_NAMES.get(method, method)


def ri_label(ri, package):
    """Resolution-of-the-identity approximations as the report writes them (Thomas Cauchy, 17/12/2026), from the
    terms given by cclib (log_data.CompDetailsGeneral.ri): the ORCA names RIJCOSX and RIJK, "RI-J" for the Coulomb
    term alone, "density fitting (Coulomb)" for Gaussian, and "RI for the correlation" (RI-MP2, double hybrids);
    None without any."""
    if not ri:
        return None
    coulomb, exchange = ri.get("J"), ri.get("K")
    parts = []
    if coulomb and exchange:
        parts.append({"COSX": "RIJCOSX", "RI": "RIJK"}.get(exchange, f"J: {coulomb}, K: {exchange}"))
    elif coulomb:
        parts.append("density fitting (Coulomb)" if package == "gaussian" else "RI-J")
    elif exchange:
        parts.append(f"K: {exchange}")
    if ri.get("C"):
        parts.append("RI for the correlation")
    return "; ".join(parts) or None


def latex_number(value):
    """0.1, 0.01, 0.001 as decimals; smaller values as powers of ten ($10^{-6}$, $2 \\times 10^{-5}$)."""
    if value >= 1e-3:
        return f"{value:g}"
    mantissa, exponent = f"{value:.0e}".split("e")
    power = f"10^{{{int(exponent)}}}"
    return f"${power}$" if mantissa == "1" else f"${mantissa} \\times {power}$"


def print_cutoff_label(cutoff):
    """LaTeX of the printing cutoff of the amplitudes of a log (data_enrichment.excited_states.
    checked_print_cutoff): "amplitudes printed: $|c| > 0.1$ (default)", "amplitudes printed: weight
    $c^2 > 10^{-6}$ (tprint 1e-6)"; None without a cutoff.

    Why (Thomas Cauchy, 08/12/2026, docs/decisions/2026-12-08-amplitude-threshold.md): the pictures
    of the excited states use the printed amplitudes only; the reader sees how complete they are
    for every log (the warning on the states whose printed X^2 sum to less than 0.99 is kept)."""
    if not cutoff:
        return None
    value = latex_number(cutoff["value"])
    if cutoff["source"] == "smallest printed amplitude":
        return f"smallest printed amplitude $|c| = {value.strip('$')}$"
    if cutoff["quantity"] == "weight":
        text = f"amplitudes printed: weight $c^2 > {value.strip('$')}$"
        default = "default tprint"
    else:
        text = f"amplitudes printed: $|c| > {value.strip('$')}$"
        default = "default"
    return text + f" ({escape_latex(cutoff['source']) if cutoff['source'] else default})"


def fill_computational_details_section(doc, computed_data: ComputedData):
    """Computational details section: a table of the settings, each value with its log files
    when they differ (render_grouped_values_with_logs), then one table with a row per log
    file for what is specific to each one (convergence of the optimization, nuclear
    repulsion energy, temperature, excited states).

    The specific values were blocks of rows under 'Logfile : <name>' (two pages for the
    acetone test series); the table holds them in a few lines and shows the thresholds once
    when they are the same for every optimization.
    """
    with doc.create(Section('COMPUTATIONAL DETAILS')) :

        ref_id = computed_data.metadata.ref_log_file_idx
        log_files = computed_data.metadata.log_files
        general = computed_data.comp_details.general
        package = general.package
        software = str(package).lower() if package else None

        programs = [program_label(package, v) if v is not None else None for v in general.package_version]
        functional = [functional_label(f, d) if f is not None else None
                      for f, d in zip(general.functional, general.dispersion)]

        doc.append(NoEscape(r'\begin{footnotesize}'))
        with doc.create(LongTable("p{0.3\\textwidth} " + RAGGED + "{0.66\\textwidth}")) as param_table:
            render_grouped_values_with_logs(param_table, 'Program', programs, log_files, ref_id, table_col=2)
            methods = [method_label(m, f) for m, f in zip(general.last_theory, general.functional)]
            render_grouped_values_with_logs(param_table, 'Computational method', methods, log_files, ref_id, table_col=2)
            render_grouped_values_with_logs(param_table, 'Functional', functional, log_files, ref_id, table_col=2)
            render_grouped_values_with_logs(param_table, 'Basis set', general.basis_set_name, log_files, ref_id, table_col=2)
            render_grouped_values_with_logs(param_table, 'Number of basis functions', general.basis_set_size, log_files, ref_id, table_col=2)
            # No "Electronic structure" row (closed / open shell): the table of the energies
            # gives restricted / unrestricted for each log (27/11/2026, redundant)
            render_grouped_values_with_logs(param_table, 'Integration grid', general.integration_grid, log_files, ref_id, table_col=2)
            render_grouped_values_with_logs(param_table, 'RI approximation', [ri_label(ri, software) for ri in general.ri],
                                            log_files, ref_id, table_col=2)
            render_grouped_values_with_logs(param_table, 'Auxiliary basis set',
                                            [", ".join(names) if names else None for names in general.auxiliary_basis_sets],
                                            log_files, ref_id, table_col=2)
            render_grouped_values_with_logs(param_table, 'Solvent', general.solvent, log_files, ref_id, table_col=2)

            # Targets of the last SCF of the reference log
            scf_targets = general.scf_targets
            scfTargets = scf_targets[ref_id][-1] if scf_targets[ref_id] else None
            if software == "gaussian" and scfTargets is not None and len(scfTargets) >= 3:
                param_table.add_row(["SCF convergence targets",
                                     f"RMS density {scfTargets[0]:g}, max density {scfTargets[1]:g}, "
                                     f"energy {scfTargets[2]:g} (reference log)"])
            if software == "gamess" and scfTargets is not None:
                param_table.add_row(["SCF convergence target", f"density {scfTargets[0]:g} (reference log)"])
        doc.append(NoEscape(r'\end{footnotesize}'))

        render_log_specific_table(doc, computed_data, software)


def render_log_specific_table(doc, computed_data: ComputedData, software):
    """Table with one row per log file: convergence of the optimization (value, and the
    threshold in a first row when it is the same for all), nuclear repulsion energy,
    temperature and anharmonicity of the frequencies, excited states read."""
    ref_id = computed_data.metadata.ref_log_file_idx
    log_files = computed_data.metadata.log_files
    geometric_targets = computed_data.comp_details.geometry.geometric_targets
    geometric_values = computed_data.results.geometry.geometric_values
    temperature = computed_data.comp_details.freq.temperature
    anharmonicity = computed_data.comp_details.freq.anharmonicity
    nre = computed_data.results.geometry.nuclear_repulsion_energy_from_xyz
    et_sym = computed_data.results.excited_states.et_sym
    print_cutoffs = computed_data.comp_details.excited_states.amplitude_print_cutoff

    criteria = GEOMETRY_CRITERIA.get(software, [])
    n_crit = len(criteria)
    order = reference_first(len(log_files), ref_id)
    geo = {}
    for i in order:
        if n_crit and geometric_targets[i] is not None and geometric_values[i] is not None \
                and len(geometric_targets[i]) >= n_crit and len(geometric_values[i][-1]) >= n_crit:
            geo[i] = (list(geometric_values[i][-1][:n_crit]), list(geometric_targets[i][:n_crit]))
    same_targets = len({tuple(t) for _, t in geo.values()}) == 1
    show_geo = bool(geo)

    rows = []
    for i in order:
        other = []
        # LaTeX fragments (the printing cutoff has a formula): the text is escaped here
        if temperature[i] is not None:
            other.append(escape_latex(f"T = {temperature[i]:.2f} K"))
        if anharmonicity[i] is not None:
            other.append("anharmonic")
        states = states_summary(et_sym[i])
        if states:
            other.append(escape_latex(states))
        cutoff = print_cutoff_label(print_cutoffs[i])
        if cutoff:
            other.append(cutoff)
        if i not in geo and nre[i] is None and not other:
            continue
        cells = [log_files[i]]
        if show_geo:
            if i in geo:
                values, targets = geo[i]
                cells += [f"{v:.6f}" if same_targets else f"{v:.6f} ({t:.6f})" for v, t in zip(values, targets)]
            else:
                cells += [""] * n_crit
        cells.append(f"{nre[i]:.5f}" if nre[i] is not None else "")
        cells.append(NoEscape("; ".join(other)))
        rows.append(cells)
    if not rows:
        return

    ncols = 1 + (n_crit if show_geo else 0) + 2
    doc.append(NoEscape(r'\begin{footnotesize}'))
    doc.append(NoEscape(r'\begin{center}'))
    with doc.create(Tabular(RAGGED + "{0.17\\textwidth}" + " c" * (ncols - 3) + " c " + CENTERED + "{0.22\\textwidth}")) as table:
        title = "Table. Specific results of each log file"
        if show_geo:
            title += (": convergence of the geometry optimization (last step, atomic units)"
                      + ("" if same_targets else ", value (threshold)"))
        table.add_row([MultiColumn(ncols, align='c', data=title)])
        table.add_hline()
        table.add_row(["Log file"] + (criteria if show_geo else [])
                      + [NoEscape(r"$E_{\mathrm{nuc}}$ (hartrees)"), "Other"])
        table.add_hline()
        if show_geo and same_targets:
            targets = next(iter(geo.values()))[1]
            table.add_row([italic("Threshold")] + [f"{t:.6f}" for t in targets] + ["", ""])
        for cells in rows:
            table.add_row(cells)
        table.add_hline()
    doc.append(NoEscape(r'\end{center}'))
    doc.append(NoEscape(r'\end{footnotesize}'))
