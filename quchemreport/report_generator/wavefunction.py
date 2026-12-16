"""Report section: the wavefunction (energies of the logs, molecular orbitals, MEP maps and extrema,
population analysis).

Moved from generate_report.py, unchanged (step 6 of the review, 04/12/2026).
"""

import json
from collections import defaultdict
import numpy as np
from pylatex import Document, Section, MultiColumn,Tabular, LongTable
from pylatex.base_classes import Container
from pylatex.utils import bold, NoEscape, escape_latex
from cclib.parser.utils import PeriodicTable
from quchemreport.utility_services.picture_manifest import PictureManifest
from quchemreport.config.config import Config, OutputInclude
from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.utility_services.settings import SurfaceColors
from quchemreport.utility_services.units import (KCAL_MOL_PER_HARTREE, PM_PER_BOHR)
from quchemreport.data_enrichment.spin_contamination import S2_CONTAMINATION
from quchemreport.data_enrichment.mep_surface import EQUIVALENT_TOL, MEP_SURFACE_ISOVALUE, PROMINENCE_MIN
from quchemreport.report_generator.layout import (
    CENTERED,
    RAGGED,
    color_of,
    figure_grid,
    isovalue_label,
    isovalue_rule_text,
    fmt_signed,
    optimized_state_name,
    trim_option)
from quchemreport.utility_services.naming import (mep_colorbar_picture, mep_picture, mo_picture,
                                                  orbital_name, second_view)


def serialize_energies_data(total_energy, homo_ind, MO_energies, MO_labels, MO_indexes, optimized_state_energy=None):
    """Canonical JSON of the energy data of a model, to group models with the same table row
    (an optimized excited state is never grouped with a model of another state energy)."""
    return json.dumps({
        "total_energy": total_energy,
        "optimized_state_energy": optimized_state_energy,
        "homo_ind": homo_ind,
        "MO_energies": MO_energies,
        "MO_labels": MO_labels,
        "MO_indexes": MO_indexes,
    }, sort_keys=True)


def optimized_state_cell(computed_data: ComputedData, config: Config, i: int) -> str:
    """'-114.22851 (S1)': energy (hartree) and name of the optimized excited state of model i
    (opt_es, freq_es), "" when there is none or it was not computed (compute warned)."""
    energy = computed_data.results.wavefunction.optimized_state_energy[i]
    if energy is None:
        return ""
    name = optimized_state_name(computed_data, config, i)
    # "S1 (state 2 of the log)": the table of the log files gives the detail
    return "%.5f" % energy + (f" ({name.split(' (')[0]})" if name else "")


def has_optimized_states(computed_data: ComputedData, log_indexes: list[int]) -> bool:
    """Whether one of the models is an excited-state optimization or frequency job."""
    job_types = computed_data.comp_details.general.job_type
    return any("_es" in job for i in log_indexes for job in (job_types[i] or []))


def energies_rows(computed_data: ComputedData, log_indexes: list[int], config: Config,
                  with_state: bool) -> list[list]:
    """Rows of the energy table for a group of models with the same values (see render_energies).

    Returns
    -------
    list of list
        [models, calculation, total energy, (optimized state,) HOMO number, energies of the
        requested orbitals] for each set of orbitals (one row, or alpha and beta rows for
        unrestricted models); the optimized-state cell when with_state.
    """
    log_files = computed_data.metadata.log_files
    i_log = log_indexes[0]
    total_energy = computed_data.results.wavefunction.total_molecular_energy[i_log]
    homo_ind = computed_data.results.wavefunction.homo_indexes[i_log]
    MO_energies = computed_data.results.wavefunction.MO_energies[i_log]
    MO_labels = computed_data.derived.wavefunction.MO_analysis.MO_labels[i_log]
    MO_indexes = computed_data.derived.wavefunction.MO_analysis.MO_indexes[i_log]
    models = ", ".join(log_files[idx] for idx in log_indexes)
    energy = "%.5f" % total_energy if total_energy is not None else ""
    if len(homo_ind) == 2:
        kinds = ["unrestricted, $\\alpha$", "unrestricted, $\\beta$"]
    else:
        multiplicity = computed_data.molecule.multiplicity[i_log]
        # ROHF/ROKS: one set of orbitals, the HOMO is the highest singly occupied MO
        kinds = ["restricted open-shell" if multiplicity is not None and multiplicity > 1 else "restricted"]
    rows = []
    for spin, kind in enumerate(kinds):
        values = ["%.2f" % MO_energies[spin][MO_indexes[spin][k]] for k in range(len(MO_labels[spin]))]
        state = [optimized_state_cell(computed_data, config, i_log) if spin == 0 else ""] if with_state else []
        rows.append([models if spin == 0 else "", NoEscape(kind), energy if spin == 0 else ""] + state
                    + [homo_ind[spin] + 1] + values)
    return rows


def render_energies(section, computed_data: ComputedData, config: Config) -> bool:
    """Energy tables of all the models (one table per group of identical values).

    Why the column "Optimized state" (review finding 1.2, maintainer's decision of 03/12/2026):
    the Energy of an opt_es / freq_es model is the ground state at the excited-state geometry,
    E_S0(R_S1), read as the energy of S1 before; the energy of the optimized state E_S1(R_S1)
    (data_enrichment.optimized_excited_states.compute_optimized_state_energies) gets its own
    column, named (S1, T1...), and a note says what both are. Column and note only when there is
    such a model. Words in the table, symbols in the code and docs (maintainer's notation).

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    n_logs = len(computed_data.results.wavefunction.MO_energies)
    ref_id = computed_data.metadata.ref_log_file_idx

    seen = defaultdict(list)

    for i in range(n_logs):
        total_energy = computed_data.results.wavefunction.total_molecular_energy[i]
        homo_ind = computed_data.results.wavefunction.homo_indexes[i]
        MO_energies = computed_data.results.wavefunction.MO_energies[i]
        MO_labels = computed_data.derived.wavefunction.MO_analysis.MO_labels[i]
        MO_indexes = computed_data.derived.wavefunction.MO_analysis.MO_indexes[i]

        if (
            total_energy is None 
            or homo_ind is None 
            or MO_energies is None
            or MO_labels is None
            or MO_indexes is None
        ):
            continue

        key = serialize_energies_data(total_energy, homo_ind, MO_energies, MO_labels, MO_indexes,
                                      computed_data.results.wavefunction.optimized_state_energy[i])
        seen[key].append(i)

    # Find the group of data tha contains the reference
    groups = list(seen.values())
    ref_group = None
    other_groups = []

    # Put the reference first in its own data group
    for group in groups:
        if ref_id in group:
            group.remove(ref_id)
            group.insert(0, ref_id)
            ref_group = group
        else:
            other_groups.append(group)

    # One table for all the models: the six tables of the acetone test series (one per group
    # of models) repeated the same rows; the group of the reference comes first.
    ordered = ([ref_group] if ref_group is not None else []) + other_groups
    if not ordered:
        return False
    labels = [label.replace("_alpha", "").upper()
              for label in computed_data.derived.wavefunction.MO_analysis.MO_labels[ordered[0][0]][0]]
    n = len(labels)
    open_shell = any(len(computed_data.results.wavefunction.homo_indexes[g[0]]) == 2 for g in ordered)
    with_state = has_optimized_states(computed_data, [i for group in ordered for i in group])
    state_columns = ["Optimized state"] if with_state else []
    width = 4 + len(state_columns) + n
    # tabular, not longtable: the header was left alone at the bottom of a page
    section.append(NoEscape(r'\begin{footnotesize}'))
    if with_state:
        # The column "Optimized state" made the h2co table (4 orbitals) 29.97 pt wider than the
        # text (pdflatex Overfull \hbox, 03/12/2026); 4 pt instead of 6 pt between the columns
        # gives 2 x 2 pt x 9 columns = 36 pt back. Local to the footnotesize group; the tables
        # without optimized states keep the default.
        section.append(NoEscape(r'\setlength{\tabcolsep}{4pt}'))
    with section.create(Tabular(RAGGED + "{0.2\\textwidth} " + CENTERED + "{0.13\\textwidth} c c"
                                + " c" * len(state_columns) + " c" * n)) as table:
        table.add_row([MultiColumn(width, align='l',
                                   data="Table. Total energy (hartrees) and orbital energies (eV)"
                                        + (" (one row per spin for the unrestricted calculations)"
                                           if open_shell else ""))])
        table.add_hline()
        table.add_row(["Models", "Calculation", "Energy"] + state_columns + ["HOMO no."] + labels)
        table.add_hline()
        for group in ordered:
            rows = energies_rows(computed_data, group, config, with_state)
            for row in rows:
                # groups computed with other orbital lists (should not happen) are padded
                table.add_row((row + [""] * n)[:width])
        table.add_hline()
    section.append(NoEscape(r'\end{footnotesize}'))
    note = energy_method_note(computed_data, [i for group in ordered for i in group])
    if with_state:
        note = (note + " " if note else "") + OPTIMIZED_STATE_NOTE
    if note:
        section.append(NoEscape(r'\par\noindent{\small ' + escape_latex(note) + r'}\par\medskip'))
    spin_note = spin_contamination_note(computed_data, [i for group in ordered for i in group])
    if spin_note:
        section.append(NoEscape(r'\par\noindent{\small ' + spin_note + r'}\par\medskip'))
    return True


def spin_contamination_note(computed_data: ComputedData, log_indexes: list[int]) -> str:
    """LaTeX sentence under the energy table: <S^2> of the open-shell models, "" when there is none.

    Why a note and not a column (16/12/2026): the table already fills the text width with an optimized state
    (render_energies); the models with the same value are grouped."""
    groups = defaultdict(list)
    for i in log_indexes:
        state = computed_data.derived.wavefunction.spin_states[i]
        if state is not None:
            value = f"{state.s2:.4f}"
            value = rf"\textbf{{{value}}}" if state.contaminated else value
            name = escape_latex(state.log_file)
            if name not in groups[(value, state.pure_s2)]:
                groups[(value, state.pure_s2)].append(name)
    if not groups:
        return ""
    values = "; ".join(f"{value} (pure spin state: {pure:.2f}) for {', '.join(names)}"
                       for (value, pure), names in groups.items())
    return (r"$\langle S^2\rangle$ of the open-shell SCF determinants, without spin projection: " + values
            + f". In bold, more than {S2_CONTAMINATION} from the pure spin state (spin contamination).")


OPTIMIZED_STATE_NOTE = ("For the excited-state optimizations, Energy is the ground state at the optimized "
                        "excited-state geometry, and Optimized state is the energy of that excited state at "
                        "the same geometry (SCF energy plus its excitation energy); their difference is the "
                        "vertical emission energy.")


def energy_method_note(computed_data: ComputedData, log_indexes: list[int]) -> str:
    """Sentence under the energy table naming the correlated energies it gives, "" when all are
    SCF energies (Hartree-Fock or DFT, the usual case).

    Why (review finding 1.1, 02/12/2026, maintainer's choice of a note rather than a column):
    the total energy of an MP2, coupled-cluster or double-hybrid log is no longer its SCF energy
    (scanlog._total_energy); the reader is told which energy the table shows.
    """
    wavefunction = computed_data.results.wavefunction
    functionals = computed_data.comp_details.general.functional
    sentences = []
    for i in log_indexes:
        method = wavefunction.total_energy_method[i]
        if method in (None, "SCF"):
            continue
        if method == "double hybrid":
            name = functionals[i] or "double hybrid"
            sentence = (f"Total energies include the MP2-like correlation of the double-hybrid "
                        f"functional ({name}).")
        else:
            sentence = f"Total energies are {method} energies (SCF energy plus the {method} correlation)."
        if sentence not in sentences:
            sentences.append(sentence)
    return " ".join(sentences)


def render_reference_MO_diagram(section: Container, output_dir: str, computed_data: ComputedData, layout: str, *,
                          colors: SurfaceColors, pictures: PictureManifest) -> bool:
    """Pictures of the requested orbitals of the reference (two views when the molecule needs them).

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
    ref_id = computed_data.metadata.ref_log_file_idx
    homo_ind = computed_data.results.wavefunction.homo_indexes[ref_id]
    MO_labels = computed_data.derived.wavefunction.MO_analysis.MO_labels[ref_id]
    
    # Skip if no data to display
    if (
        homo_ind == None
        or MO_labels == None
        or len(MO_labels[0]) == 0
    ):
        return False
    
    # All the requested orbitals in one grid of two pictures per row (figure_grid), instead of
    # one figure per orbital
    cells = []
    # Unrestricted calculation: alpha and beta orbitals of each label side by side
    if len(homo_ind) == 2:
        for label_alpha, label_beta in zip(MO_labels[0], MO_labels[1]):
            nomPng_alpha = mo_picture(ref_id, label_alpha)
            nomPng_beta  = mo_picture(ref_id, label_beta)
            base_label = label_alpha.replace("_alpha", "").upper()
            pngs = [nomPng_alpha, nomPng_beta]
            present = [pictures.drawn(png) for png in pngs]
            if all(present):
                cells.append((pngs, escape_latex(base_label) + isovalue_label(nomPng_alpha, pictures, r"$\alpha$: ")
                               + isovalue_label(nomPng_beta, pictures, r"$\beta$: ")))
            elif present[0]:
                cells.append(([nomPng_alpha], escape_latex(base_label) + r" ($\alpha$)"
                              + isovalue_label(nomPng_alpha, pictures)))
            elif present[1]:
                cells.append(([nomPng_beta], escape_latex(base_label) + r" ($\beta$)"
                              + isovalue_label(nomPng_beta, pictures)))
    # Restricted calculation: one picture per orbital, or two views
    else:
        for label in MO_labels[0]:
            nomPng = mo_picture(ref_id, label)
            pngs = pictures.views(nomPng)
            if pngs:
                cells.append((pngs, escape_latex(label.upper()) + isovalue_label(nomPng, pictures)))
    if not cells:
        return False
    two = any(len(pngs) == 2 for pngs, _ in cells)
    if len(homo_ind) == 2:
        views = r" ($\alpha$ left, $\beta$ right)" if two else ""
    else:
        views = " (two points of view)" if two else ""
    # Two orbitals per row also with two pictures per orbital (alpha/beta or two views): one
    # orbital per row put 4 orbitals on 2-3 pages (O2, HCFClBr with camera_views: 2, 26/11/2026)
    figure_grid(section, cells, 2, max_width=None if two else 0.4, escapeCaption=False, caption=
                f"Molecular orbitals of the reference{views}. "
                f"{escape_latex(color_of('MO', 'positive', True, colors=colors))} and {escape_latex(color_of('MO', 'negative', colors=colors))} "
                f"show opposite orbital phases. {isovalue_rule_text('MO', pictures)}"
                f"{degenerate_note(computed_data, ref_id)} "
                f"(Source: {escape_latex(computed_data.metadata.log_files[ref_id])})", output_dir=output_dir)
    return True


def degenerate_note(computed_data: ComputedData, ref_id):
    """Sentence naming the shown orbitals that are degenerate
    (data_enrichment.wavefunction.degenerate_groups) and how their pairs are drawn
    (data_enrichment.wavefunction.show_degenerate_pairs); empty when there is none."""
    homo_ind = computed_data.results.wavefunction.homo_indexes[ref_id]
    spins = computed_data.derived.wavefunction.MO_analysis.degenerate_groups[ref_id]
    if not spins or not homo_ind:
        return ""
    groups = []
    for spin, spin_groups in enumerate(spins):
        for group in spin_groups:
            names = "/".join(orbital_name(k, homo_ind[spin]) for k in group)
            names += {0: r" ($\alpha$)", 1: r" ($\beta$)"}[spin] if len(spins) == 2 else ""
            if names not in groups:
                groups.append(names)
    if not groups:
        return ""
    return (" Degenerate orbitals: " + ", ".join(groups) + ". Any combination of degenerate orbitals "
            "is as valid: the pictures of a degenerate pair show the two combinations seen alike from "
            "this point of view.")


def render_reference_MEP_maps(section, output_dir, computed_data: ComputedData, layout, *, pictures: PictureManifest):
    """MEP figure of the reference (picture, colour bar, caption giving the surface and the
    colour scale) followed by the table of its extrema (full reports only until 10/12/2026).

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
    ref_id = computed_data.metadata.ref_log_file_idx
    maps = computed_data.derived.wavefunction.MEP_maps
    # the isovalue of the picture (visualization_engine.wavefunction.viz_MEP); the fallback
    # was 0.002, the isovalue used before November 2026 (review finding 1.13)
    isovalue = maps.surface_isovalue or MEP_SURFACE_ISOVALUE
    extrema = maps.surface_extrema or []
    
    # MEP figure (visualization_engine.wavefunction.viz_MEP): fixed, symmetric colour scale,
    # with its colour bar
    nomPng = mep_picture(ref_id)
    nomBar = mep_colorbar_picture(ref_id)
    color_range = maps.color_range
    # The contour of the electron density proposed by Bader et al. and used by Politzer and Murray
    # (audit point A4 e, 08/12/2026): cited when the picture uses it
    source = (" of Bader et al., J. Am. Chem. Soc. 1987, 109, 7968, doi:10.1021/ja00260a006, as in Politzer and "
              "Murray, Theor. Chem. Acc. 2002, 108, 134, doi:10.1007/s00214-002-0363-9"
              if abs(isovalue - 0.001) < 1e-12 else "")
    caption = ("Molecular Electrostatic Potential (MEP) mapped on the electron density isosurface "
               f"({isovalue:g} e-/bohr3{source}). Red: negative MEP (electron-rich regions), blue: positive MEP "
               "(electron-poor regions), green: close to zero")
    if color_range:
        caption += (f"; fixed colour scale from {-color_range * KCAL_MOL_PER_HARTREE:.0f} to "
                    f"+{color_range * KCAL_MOL_PER_HARTREE:.0f} kcal/mol ({-color_range:g} to +{color_range:g} a.u.), "
                    "the same for the compounds of the same charge")
    caption += ". "
    weakest = f"{PROMINENCE_MIN * KCAL_MOL_PER_HARTREE:.1f} kcal/mol"
    if extrema:
        caption += ("Numbered spheres: local minima (white) and maxima (black) of the MEP on this surface "
                    "(see the table below; equivalent extrema share a number; extrema separated from a "
                    f"stronger one by a saddle less than {weakest} deep are not shown; the numbers on the "
                    "hidden side are not written).")
    elif maps.surface_extrema is not None:
        caption += f"No local extremum of the MEP standing out by more than {weakest} on this surface."
    nomPng2 = second_view(nomPng)
    two = pictures.drawn(nomPng2)
    if two:
        caption += " Two points of view."
    if pictures.drawn(nomPng):
        section.append(NoEscape(r'\begin{figure}[H]'))
        section.append(NoEscape(r'\begin{center}'))
        if two:
            trim = trim_option([nomPng, nomPng2], output_dir)
            section.append(NoEscape(r'\includegraphics[width=8.5cm' + trim + ']{' + nomPng + r'}\hspace{2mm}'
                                    r'\includegraphics[width=8.5cm' + trim + ']{' + nomPng2 + '}'))
        else:
            section.append(NoEscape(r'\includegraphics[width=10cm' + trim_option([nomPng], output_dir) + ']{' + nomPng + '}'))
        if pictures.drawn(nomBar):
            section.append(NoEscape(r'\\'))
            section.append(NoEscape(r'\includegraphics[width=9cm]{' + nomBar + '}'))
        section.append(NoEscape(r'\end{center}'))
        section.append(NoEscape(r'\vspace{-5mm}'))
        section.append(NoEscape(r'\caption{' + escape_latex(caption) + '}'))
        section.append(NoEscape(r'\end{figure}'))
        render_MEP_extrema_table(section, computed_data, isovalue, extrema)
        return True

    return False


def render_MEP_extrema_table(section, computed_data: ComputedData, isovalue, extrema):
    """Table of the local minima and maxima of the MEP on the surface, one line per group of
    equivalent extrema, numbered as the markers of the picture: type (with the number of members),
    value in kcal/mol and a.u., nearest atoms and their distance; V_S,min and V_S,max in bold.

    Parameters
    ----------
    section : pylatex Section
    computed_data : ComputedData
    isovalue : float
        Density of the surface (e-/bohr3).
    extrema : list of dict
        mep_surface.mep_surface_extrema.
    """
    if not extrema:
        return
    ref_id = computed_data.metadata.ref_log_file_idx
    atoms_Z = computed_data.molecule.atoms_Z[ref_id]
    log_file = computed_data.metadata.log_files[ref_id]
    table_spec = "p{0.06\\textwidth}" + "".join(CENTERED + f"{{{w}\\textwidth}}" for w in (0.12, 0.16, 0.16, 0.2, 0.16))
    with section.create(LongTable(table_spec)) as table:
        table.add_row([MultiColumn(6, align=NoEscape('p{0.95\\textwidth}'), data=NoEscape(
            f"Table. Local minima and maxima of the MEP on the {isovalue:g} e-/bohr3 isosurface "
            r"($V_\mathrm{S,min}$ and $V_\mathrm{S,max}$, the most negative and most positive values, in bold). "
            f"Source: {escape_latex(log_file)}"))])
        table.add_hline()
        table.add_row(["N°", "Type", NoEscape(r"$V_\mathrm{S}$ (kcal/mol)"), NoEscape(r"$V_\mathrm{S}$ (a.u.)"),
                       "Nearest atom (N°)", "Distance (pm)"])
        table.add_hline()
        # One line per group of equivalent extrema (mep_surface: same number in the picture), with
        # the value of its most extreme member (the first one), its atoms and range of distances
        groups = {}
        for number, ext in enumerate(extrema, start=1):
            groups.setdefault(ext.group, []).append(ext)
        first = {"min": extrema[0] if extrema[0].kind == "min" else None,
                 "max": next((e for e in extrema if e.kind == "max"), None)}
        for number, members in groups.items():
            ext = members[0]
            # every nearest atom of every member (an extremum equidistant from several atoms lists them
            # all, mep_surface.nearest_atoms; known error 1.15), by element: "O (N°1, 2)", "C (N°1), N (N°2)"
            by_element = {}
            for i in sorted({i for m in members for i in m.atoms}):
                by_element.setdefault(PeriodicTable().element[atoms_Z[i]], []).append(i)
            atom = ", ".join(f"{element} (N°{', '.join(str(i + 1) for i in indices)})"
                             for element, indices in by_element.items())
            kcal = f"{ext.value * KCAL_MOL_PER_HARTREE:+.1f}"
            au = f"{ext.value:+.4f}"
            if ext is first[ext.kind]:
                kcal, au = bold(kcal), bold(au)
            kind = ("minimum" if ext.kind == "min" else "maximum") + (" (ring)" if ext.ring else "")
            if len(members) > 1:
                kind = NoEscape(escape_latex(kind) + rf" $\times${len(members)}")
            pm = sorted({round(m.distance * PM_PER_BOHR) for m in members})
            distance = f"{pm[0]}" if len(pm) == 1 else f"{pm[0]}-{pm[-1]}"
            table.add_row([str(number), kind, kcal, au, atom, distance])
        table.add_hline()
        if any(len(members) > 1 for members in groups.values()):
            table.add_row([MultiColumn(6, align=NoEscape('p{0.95\\textwidth}'), data=NoEscape(
                r"\footnotesize $\times n$: n equivalent extrema (atoms equivalent in the molecular graph, values within "
                f"{EQUIVALENT_TOL * KCAL_MOL_PER_HARTREE:.1f} kcal/mol), with the same number in the picture; "
                r"the value is that of the most extreme one."))])
        if any(ext.ring for ext in extrema):
            table.add_row([MultiColumn(6, align='l', data=NoEscape(
                r"\footnotesize Ring: the same value all around the axis of the linear molecule "
                r"(marker at the top of the picture)."))])


def render_reference_population_analysis(section, computed_data: ComputedData, layout):
    """Statistics of the atomic charges of the reference and table of the atoms whose charge
    deviates by more than one standard deviation (full reports only until 10/12/2026).

    Returns
    -------
    bool
        Whether something was added to the section.
    """

    ref_id = computed_data.metadata.ref_log_file_idx
    log_file = computed_data.metadata.log_files[ref_id]
    atoms_Z = computed_data.molecule.atoms_Z[ref_id]
    mulliken = np.array(computed_data.results.wavefunction.Mulliken_partial_charges or [])
    hirshfeld = np.array(computed_data.results.wavefunction.Hirshfeld_partial_charges or [])
    cm5 = np.array(computed_data.results.wavefunction.CM5_partial_charges or [])
    derived = computed_data.derived.wavefunction.pop_analysis
    indices = computed_data.derived.wavefunction.pop_analysis.indices
    
    stats = {
        "Mulliken": 
            (derived.Mulliken_mean, derived.Mulliken_std) if derived.Mulliken_mean is not None and derived.Mulliken_std is not None else None,
        "Hirshfeld": 
            (derived.Hirshfeld_mean, derived.Hirshfeld_std) if derived.Hirshfeld_mean is not None and derived.Hirshfeld_std is not None else None,
        "CM5": 
            (derived.CM5_partial_mean, derived.CM5_partial_std) if derived.CM5_partial_mean is not None and derived.CM5_partial_std is not None else None,
    }

    # Skip if no data to display
    stats = {k: v for k, v in stats.items() if v is not None}
    if not stats:
        return False

    # Skip if no data to display
    if not indices:
        return False

    # Display mean and std for each method available
    with section.create(LongTable("p{0.6\\textwidth}" + CENTERED + "{0.15\\textwidth}" + CENTERED + "{0.15\\textwidth}")) as stats_table:
        stats_table.add_row(
            [MultiColumn(3, align='l', data=f"Population analysis: atomic charge statistics. (Source: {log_file})")])
        for method, (mean, std) in stats.items():
            stats_table.add_row([
                f"Mean {method} atomic charge and standard deviation",
                f"{fmt_signed(mean, 4)} e",
                f"{std:.4f} e"
            ])

    # Display atoms with significant charges (exceeding ±1σ in at least one method)
    # Show all methods' charges per atom, bolding values exceeding their method-specific threshold
    n_cols = 1 + len(stats)
    col_format = "p{0.15\\textwidth}" + (CENTERED + "{0.15\\textwidth}") * (n_cols - 1)
    with section.create(LongTable(col_format)) as pop_analysis_table:
        pop_analysis_table.add_row(
            [MultiColumn(n_cols, align='l', data="Table. Population analysis: atoms with significant charge deviations.")]
        )
        # Legend for values in bold if multipe methods displayed
        if len(stats) != 1:
            pop_analysis_table.add_row(
                [MultiColumn(n_cols, align='l', data="Values in bold lie outside the ±1 standard deviation range for their respective method.")]
            )
        pop_analysis_table.add_row(
            [MultiColumn(n_cols, align='l', data=f"Source: {log_file}")]
        )
        pop_analysis_table.add_hline()
        pop_analysis_table.add_row(["Atom (N°)"] + [f"{m} charge" for m in stats])
        pop_analysis_table.add_hline()

        for idx in indices:
            atom_label = f"{PeriodicTable().element[atoms_Z[idx]]} (N°{idx+1})"
            row = [atom_label]

            for method in stats:
                charges = {
                    "Mulliken": mulliken,
                    "Hirshfeld": hirshfeld,
                    "CM5": cm5
                }[method]

                val = charges[idx]
                mean, std = stats[method]
                
                # If multiple methods displayed, draw in bold value outisde of the range
                if (
                    len(stats) != 1
                    and 
                    (
                        val < mean - std
                        or val > mean + std
                    )
                ):
                    val_str = NoEscape(r'\textbf{' + f"{val:+.3f}" + r'}')
                else:
                    val_str = f"{val:+.3f}"

                row.append(val_str)

            pop_analysis_table.add_row(row)
        pop_analysis_table.add_hline()
        
    return True


def fill_wavefunction_section(doc: Document, output_dir: str, computed_data: ComputedData, layout: str,
                              config_output: OutputInclude, config: Config, *, colors: SurfaceColors, pictures: PictureManifest) -> None:
    
    """Wavefunction section: energies, orbitals, MEP map, population analysis."""
    section = Section('WAVEFUNCTION')
    
    added_energies = False
    added_ref_MO_diagram = False
    added_ref_MEP_maps = False
    added_ref_population_analysis = False
    
    # Render energies tables for each log file when available (reference first)
    if config_output.wavefunction.MO_analysis.energies:
        added_energies = render_energies(section, computed_data, config)
    
    # Render the MO_diagram of the reference data
    if config_output.wavefunction.MO_analysis.MO_diagrams:
        added_ref_MO_diagram = render_reference_MO_diagram(section, output_dir, computed_data, layout, colors=colors,
                                                             pictures=pictures)

    # Render the MEP_maps of the reference data
    if config_output.wavefunction.MEP_maps :
        added_ref_MEP_maps = render_reference_MEP_maps(section, output_dir, computed_data, layout, pictures=pictures)
    
    # Render population population analysis on the reference
    if config_output.wavefunction.population_analysis :
        added_ref_population_analysis = render_reference_population_analysis(section, computed_data, layout)
    
    if (
        added_energies
        or added_ref_MO_diagram
        or added_ref_MEP_maps
        or added_ref_population_analysis
    ):
        doc.append(section)
