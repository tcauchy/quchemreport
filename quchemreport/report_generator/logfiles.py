"""Report section: the log files (table grouped by kind of calculation, quality warnings).

Moved from generate_report.py, unchanged (step 6 of the review, 04/12/2026).
"""

from pylatex import Section, LongTable
from pylatex.utils import bold, NoEscape, escape_latex
from quchemreport.config.config import Config
from quchemreport.utility_services.naming import states_summary
from quchemreport.report_generator.layout import (
    RAGGED,
    Xltabular,
    format_imaginary,
    imaginary_frequencies,
    optimized_state_name)
from quchemreport.report_generator.molecule import geometry_groups
from quchemreport.utility_services import messages


def quality_warnings(computed_data):
    """Warnings on the nature of the structures: optimizations that did not converge and
    imaginary frequencies (the structure is not a minimum).

    Returns
    -------
    list of str
        One sentence per problem, with its log file.
    """
    warnings = []
    log_files = computed_data.metadata.log_files
    for i, log in enumerate(log_files):
        if computed_data.results.geometry.OPT_DONE[i] is False:
            warnings.append(f"{log}: the geometry optimization did not converge "
                            "(the geometry is not a stationary point).")
        imag = imaginary_frequencies(computed_data.results.freq.vibrational_freq[i])
        if imag:
            warnings.append(f"{log}: {len(imag)} imaginary frequenc{'y' if len(imag) == 1 else 'ies'} "
                            f"({format_imaginary(imag)} cm-1): the structure is not a minimum.")
    return warnings


# Order of the calculations in the first table of the report: the usual sequence of a study
# (optimization, then the calculations at that geometry, then the excited-state optimizations).
JOB_SEQUENCE = {"opt": (0, "Ground-state optimization"), "freq": (1, "Frequencies"),
                "td": (2, "Vertical excited states"), "sp": (3, "Single points"),
                "nmr": (4, "NMR"), "opt_es": (5, "Excited-state optimizations"),
                "freq_es": (6, "Excited-state frequencies"),
                "td_es": (7, "Excited states at that geometry"),
                "sp_es": (8, "Ground state at that geometry")}


def logfile_rows(computed_data, config):
    """Rows (calculation, log file, charge and multiplicity, geometry, details) of the table
    of the log files, in the order of JOB_SEQUENCE; the calculation is only written on the
    first row of each kind."""
    ref_id = computed_data.metadata.ref_log_file_idx
    log_files = computed_data.metadata.log_files
    job_types = computed_data.comp_details.general.job_type
    charges = computed_data.molecule.charges or [None] * len(log_files)
    mults = computed_data.molecule.multiplicity or [None] * len(log_files)
    geometry_of = {}
    for _, members in geometry_groups(computed_data):
        for i in members:
            geometry_of[i] = members[0]

    def kind(i):
        jobs = [j for j in (job_types[i] or []) if j in JOB_SEQUENCE] or ["sp"]
        jobs.sort(key=lambda j: JOB_SEQUENCE[j][0])
        label = JOB_SEQUENCE[jobs[0]][1]
        if len(jobs) > 1:   # ORCA Opt Freq in one job
            label += " and " + " and ".join(JOB_SEQUENCE[j][1].lower() for j in jobs[1:])
        return JOB_SEQUENCE[jobs[0]][0], label

    rows, previous = [], None
    for i in sorted(range(len(log_files)), key=lambda i: (kind(i)[0], i)):
        order, label = kind(i)
        jobs = job_types[i] or []
        name = log_files[i] + (" (reference)" if i == ref_id else "")
        charge = "" if charges[i] is None else (f"{charges[i]:+d}" if charges[i] else "0")
        mult = "" if mults[i] is None else str(mults[i])
        first = geometry_of.get(i)
        if first is None:
            geometry = ""
        elif first != i:
            geometry = f"of {log_files[first]}"
        else:
            geometry = "optimized" if any(j.startswith("opt") for j in jobs) else "own"
        details = []
        if "td" in jobs:
            details.append(states_summary(computed_data.results.excited_states.et_sym[i]))
        if "opt_es" in jobs or "td_es" in jobs:
            state = optimized_state_name(computed_data, config, i)
            if state:
                details.append(state)
        rows.append(("" if label == previous else label, name, f"{charge}, {mult}".strip(", "),
                     geometry, "; ".join(d for d in details if d)))
        previous = label
    return rows


def role_sentence(computed_data) -> str:
    """Sentence naming the logs other than the reference that played one of its roles, "" when none (decision of Thomas
    Cauchy, 20/12/2026: only then, so that the usual report with one ground-state log is unchanged;
    docs/decisions/2026-12-20-reference-roles.md, traceability). The JSON export always gives these files."""
    reference = computed_data.metadata.log_files[computed_data.metadata.ref_log_file_idx]
    roles = {}       # role -> files, in the order met

    def add(role, log_file):
        if log_file and log_file != reference and log_file not in roles.setdefault(role, []):
            roles[role].append(log_file)
    for state in computed_data.derived.optimized_excited_states.relaxed_states or []:
        add("ground-state energy of the adiabatic energies", state.ground_state_log_file)
        add("zero-point energy of the ground state (0-0 energies)", state.ground_state_zpe_log_file)
    reactivity = computed_data.derived.reactivity
    add("neutral molecule of the electron affinity", reactivity.anion_neutral_log_file)
    add("neutral molecule of the ionization energy", reactivity.cation_neutral_log_file)
    used = [f"{role}: {', '.join(files)}" for role, files in roles.items() if files]
    return f"Logs used instead of the reference ({reference}) for the {'; '.join(used)}." if used else ""


def fill_logfiles_details_section(doc, computed_data, config: Config):
    """First section: table of the log files grouped by kind of calculation, in the order of
    a study (JOB_SEQUENCE), with charge, multiplicity, geometry and states; then the quality
    warnings.

    Why (27/11/2026, Thomas Cauchy): the former list (one log per line with its type in
    brackets, then the reference and the optimized states on separate rows, and the charges
    and multiplicities in the molecule section) did not show how the calculations follow
    each other. The geometry column says which logs are at the geometry of which
    optimization."""
    with doc.create(Section('LOGFILES DETAILS')) :

        rows = logfile_rows(computed_data, config)
        # xltabular: the columns X share the text width (a longtable with fixed widths was
        # wider than the text with its column separations, 27/11/2026); \hsize factors sum to
        # the number of X columns. Log file names may break after "_".
        spec = (r">{\hsize=1.15\hsize\raggedright\arraybackslash}X "
                r">{\hsize=1.15\hsize\centering\arraybackslash}X c "
                r">{\hsize=0.95\hsize\centering\arraybackslash}X "
                r">{\hsize=0.75\hsize\centering\arraybackslash}X")
        breakable = lambda text: NoEscape(escape_latex(text).replace(r"\_", r"\_\allowbreak{}"))
        with doc.create(Xltabular(spec)) as log_table:
            log_table.add_hline()
            log_table.add_row(["Calculation", "Log file", "Charge, mult.", "Geometry", "States"])
            log_table.add_hline()
            for k, row in enumerate(rows):
                if k and row[0]:
                    log_table.append(NoEscape(r'\noalign{\vskip 1mm}'))   # space between kinds
                log_table.add_row([row[0], breakable(row[1]), row[2], breakable(row[3]), row[4]])
            log_table.add_hline()

        sentence = role_sentence(computed_data)
        if sentence:
            doc.append(NoEscape(r"\noindent{\footnotesize " + escape_latex(sentence) + r"\par}\medskip"))

        # Non-converged optimizations and imaginary frequencies
        warnings = quality_warnings(computed_data)
        for warning in warnings:
            messages.warning(warning)
        if warnings:
            with doc.create(LongTable("p{0.2\\textwidth} " + RAGGED + "{0.76\\textwidth}")) as log_table:
                log_table.add_row([bold('Warnings'), bold("\n".join(warnings))])
