"""Report section: computational details (program, method, basis set, solvent, criteria of each log).

Moved from generate_report.py, unchanged (step 6 of the review, 04/12/2026).
"""

import re
from pylatex import Section, MultiColumn,Tabular, LongTable
from pylatex.utils import italic, NoEscape
from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.utility_services.log_data import functional_label
from quchemreport.utility_services.naming import spin_letter
from quchemreport.report_generator.layout import (CENTERED, RAGGED, reference_first,
                                                  render_grouped_values_with_logs)


def program_label(package, version):
    """Program and version as chemists write them: 'Gaussian 09, revision D.01' (cclib
    package_version '2009+D.01'), 'ORCA 6.1.0' ('6.1.0.post0')."""
    names = {"gaussian": "Gaussian", "orca": "ORCA", "gamess": "GAMESS"}
    name = names.get(str(package).lower(), str(package)) if package else ""
    if version is None:
        return name or None
    v = str(version)
    if name == "Gaussian":
        m = re.match(r"(\d{4})\+(\S+)", v)
        if m:
            return f"Gaussian {m.group(1)[2:]}, revision {m.group(2)}"
    if name == "ORCA":
        v = v.split(".post")[0]
    return f"{name} {v}".strip()


def states_summary(et_sym):
    """'10 singlets, 10 triplets' from the symmetries of the states read in the log."""
    if not et_sym:
        return ""
    counts = {}
    for sym in et_sym:
        letter = spin_letter(sym)
        kind = {"S": "singlet", "T": "triplet"}.get(letter, "state")
        counts[kind] = counts.get(kind, 0) + 1
    order = ["singlet", "triplet", "state"]
    return ", ".join(f"{counts[kind]} {kind}{'s' if counts[kind] > 1 else ''}"
                     for kind in order if kind in counts)


# Columns of the geometry convergence criteria (cclib geovalues / geotargets) by program
GEOMETRY_CRITERIA = {
    "gaussian": ["Max force", "RMS force", "Max displ.", "RMS displ."],
    "gamess": ["Max force", "RMS force"],
}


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
            render_grouped_values_with_logs(param_table, 'Computational method', general.last_theory, log_files, ref_id, table_col=2)
            render_grouped_values_with_logs(param_table, 'Functional', functional, log_files, ref_id, table_col=2)
            render_grouped_values_with_logs(param_table, 'Basis set', general.basis_set_name, log_files, ref_id, table_col=2)
            render_grouped_values_with_logs(param_table, 'Number of basis functions', general.basis_set_size, log_files, ref_id, table_col=2)
            # No "Electronic structure" row (closed / open shell): the table of the energies
            # gives restricted / unrestricted for each log (27/11/2026, redundant)
            render_grouped_values_with_logs(param_table, 'Integration grid', general.integration_grid, log_files, ref_id, table_col=2)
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
        if temperature[i] is not None:
            other.append(f"T = {temperature[i]:.2f} K")
        if anharmonicity[i] is not None:
            other.append("anharmonic")
        states = states_summary(et_sym[i])
        if states:
            other.append(states)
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
        cells.append("; ".join(other))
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
