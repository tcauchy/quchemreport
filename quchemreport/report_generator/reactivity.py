"""Report section: reactivity (conceptual DFT indices, condensed and 3D Fukui functions).

Moved from generate_report.py, unchanged (step 6 of the review, 04/12/2026).
"""

import numpy as np
from pylatex import Document, Section, MultiColumn,Tabular
from pylatex.base_classes import Container
from pylatex.utils import NoEscape, escape_latex
from cclib.parser.utils import PeriodicTable
from quchemreport.utility_services.picture_manifest import PictureManifest
from quchemreport.config.config import OutputInclude
from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.data_enrichment.spin_contamination import S2_CONTAMINATION
from quchemreport.utility_services.settings import SurfaceColors
from quchemreport.report_generator.layout import (RAGGED, color_of, figure_grid, fmt_signed, isovalue_label,
                                                  isovalue_rule_text)
from quchemreport.utility_services.naming import dual_descriptor_picture, fukui_picture, second_view


def spin_cell(ion, state):
    """'0.8805 (cation; pure: 0.75)', in bold when contaminated; "" without a spin state."""
    if state is None:
        return ""
    s2 = f"{state.s2:.4f}"          # 4 decimals: the value of the log (Gaussian prints 4, ORCA 6)
    return NoEscape((rf"\textbf{{{s2}}}" if state.contaminated else s2) + f" ({ion}; pure: {state.pure_s2:.2f})")


def render_CDFT_global_indices(section, computed_data: ComputedData, layout):
    """Table of the conceptual DFT global indices (A, I, electronegativity, hardness, electrophilicity, DeltaN).

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    
    A = computed_data.results.wavefunction.A
    I = computed_data.results.wavefunction.I
    Chi = computed_data.results.wavefunction.Chi
    Eta = computed_data.results.wavefunction.Eta
    Omega = computed_data.results.wavefunction.Omega
    DeltaN = computed_data.results.wavefunction.DeltaN
    
    # Skip if no data to display
    if (
        A == None
        and I == None
        and Chi == None
        and Eta == None
        and Omega == None
        and DeltaN == None
    ):
        return False
    
    # One titled table: "CDFT indices:" was repeated in front of every row
    rows = [("Electron affinity (A)", A, "%.3f eV"), ("Ionization potential (I)", I, "%.3f eV"),
            ("Electronegativity ($\\chi$)", Chi, "%.3f eV"), ("Hardness ($\\eta$)", Eta, "%.3f eV"),
            ("Electrophilicity ($\\omega$)", Omega, "%.3f eV"),
            ("Electron flow ($\\Delta N$)", DeltaN, "%.4f e")]
    # <S^2> of the ion behind A and I, in a third column when an ion is an open shell (audit finding F-SCI-4,
    # Thomas Cauchy, 16/12/2026): a contaminated ion makes A, I and all the indices doubtful
    ions = {"Electron affinity (A)": ("anion", computed_data.derived.reactivity.anion_spin),
            "Ionization potential (I)": ("cation", computed_data.derived.reactivity.cation_spin)}
    with_spin = any(state is not None for _, state in ions.values())
    width = 3 if with_spin else 2
    section.append(NoEscape(r'\begin{center}'))
    with section.create(Tabular("l c" + " c" * with_spin)) as CDFT_indicies_table:
        CDFT_indicies_table.add_row([MultiColumn(width, align='c', data="Table. Conceptual DFT global indices.")])
        CDFT_indicies_table.add_hline()
        if with_spin:
            CDFT_indicies_table.add_row(["", "", NoEscape(r"$\langle S^2\rangle$ of the ion")])
        for label, value, form in rows:
            if value is not None:
                ion, state = ions.get(label, (None, None))
                CDFT_indicies_table.add_row([NoEscape(label), form % value]
                                            + ([spin_cell(ion, state)] if with_spin else []))
        CDFT_indicies_table.add_hline()
        if with_spin:
            CDFT_indicies_table.add_row([MultiColumn(width, align=NoEscape(RAGGED + '{0.6\\textwidth}'), data=NoEscape(
                r"\footnotesize $\langle S^2\rangle$: SCF determinant, without spin projection, and its value for a "
                rf"pure spin state; in bold, more than {S2_CONTAMINATION} away (spin contamination: the indices and the "
                r"Fukui functions are approximate)."))])
        # The convention of the hardness differs between papers by a factor 2 (audit point A4 b,
        # Thomas Cauchy, 08/12/2026): named here with the references
        CDFT_indicies_table.add_row([MultiColumn(width, align=NoEscape(RAGGED + '{0.6\\textwidth}'), data=NoEscape(
            r"\footnotesize $A = E(N) - E(N+1)$, $I = E(N-1) - E(N)$; $\chi = (I + A)/2$, $\eta = I - A$, "
            r"$\omega = \chi^2/2\eta$, $\Delta N = \chi/\eta$: Parr, Szentp\'aly, Liu, J. Am. Chem. Soc. 1999, "
            r"121, 1922, doi:10.1021/ja983494x (Parr and Pearson, J. Am. Chem. Soc. 1983, 105, 7512, "
            r"doi:10.1021/ja00364a005, define $\eta = (I - A)/2$)."))])
    section.append(NoEscape(r'\end{center}'))
    return True


# Molecules up to this number of atoms list every atom in the condensed Fukui table; larger
# ones only the atoms whose dual descriptor is more than one standard deviation from the mean.
# Why (26/11/2026): the outlier rule alone gave an empty table for symmetric molecules (O2: both
# atoms equal) and was not explained in the caption.
FUKUI_ALL_ATOMS = 20


def fukui_table_atoms(n_atoms, fplus, fminus, fdual):
    """Atom indexes of the condensed Fukui table and whether all the atoms are listed.

    Sorted by dual descriptor when there is one. Every atom up to FUKUI_ALL_ATOMS atoms (or when
    no atom stands out), otherwise the atoms whose dual descriptor departs from the mean by more
    than one standard deviation."""
    has_value = [i for i in range(n_atoms)
                 if (i < len(fplus) and fplus[i] is not None) or (i < len(fminus) and fminus[i] is not None)
                 or (i < len(fdual) and fdual[i] is not None)]
    if len(fdual) == 0:
        return has_value, True
    fd = np.array([np.nan if v is None else v for v in fdual], dtype=float)
    order = [i for i in np.argsort(fd) if i in has_value]
    if n_atoms <= FUKUI_ALL_ATOMS:
        return order, True
    mean, dev = np.nanmean(fd), np.nanstd(fd)
    picked = [i for i in order if abs(fd[i] - mean) > dev]
    return (picked, False) if picked else (order, True)


def render_fukui_table(doc, atoms_Z, fplus, fminus, fdual, title):
    """Table of condensed Fukui functions (f+, f-, dual descriptor) per atom, for one charge
    model (Mulliken or Hirshfeld); atoms chosen by fukui_table_atoms.
    """
    if len(fplus) == 0 and len(fminus) == 0:
        return
    ind, all_atoms = fukui_table_atoms(len(atoms_Z), fplus, fminus, fdual)
    if not ind:
        return
    which = "" if all_atoms else (" Atoms whose dual descriptor departs from the mean by more than"
                                  " one standard deviation.")

    doc.append(NoEscape(r'\begin{center}'))
    # No empty p{0cm} side columns: their width made the header cells overlap
    with doc.create(Tabular('lccc')) as fukui_table:
        fukui_table.add_row([MultiColumn(4, align='c', data=f"Table. Condensed Fukui functions based on {title} charges.")])
        fukui_table.add_hline()
        fukui_table.add_row(["Atom", NoEscape(r"Dual descriptor $f^+ - f^-$"),
                             NoEscape(r"Electrophilicity $f^+$"), NoEscape(r"Nucleophilicity $f^-$")])
        fukui_table.add_hline()
        for i in ind:
            values = [v[i] if i < len(v) else None for v in (fdual, fplus, fminus)]
            atom_label = "%s%d" % (PeriodicTable().element[atoms_Z[i]], i + 1)
            fukui_table.add_row([atom_label] + [fmt_signed(v, 2) if v is not None else "" for v in values])
        fukui_table.add_hline()
        # The reference is under the table, as for the global indices: in the title, on one line since 08/12/2026, it
        # made the table 88.5 pt wider than the text, cut at the edge of the page (seen on 16/12/2026)
        fukui_table.add_row([MultiColumn(4, align=NoEscape(RAGGED + '{0.7\\textwidth}'), data=NoEscape(
            r"\footnotesize" + which + " Yang and Mortier, J. Am. Chem. Soc. 1986, 108, 5708, doi:10.1021/ja00279a008."))])
    doc.append(NoEscape(r'\end{center}'))


def render_condensed_fukui_functions(section, computed_data: ComputedData):

    """Tables of condensed Fukui functions for the available charge models.

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    def safe(val): return val if val is not None else [] 
    
    ref_id = computed_data.metadata.ref_log_file_idx
    atoms_Z = computed_data.molecule.atoms_Z[ref_id]

    condensed_fplus_hirshfeld = safe(computed_data.results.wavefunction.condensed_fplus_hirshfeld)
    condensed_fminus_hirshfeld = safe(computed_data.results.wavefunction.condensed_fminus_hirshfeld)
    condensed_dual_hirshfeld = safe(computed_data.results.wavefunction.condensed_dual_hirshfeld)

    condensed_fplus_mulliken = safe(computed_data.results.wavefunction.condensed_fplus_mulliken)
    condensed_fminus_mulliken = safe(computed_data.results.wavefunction.condensed_fminus_mulliken)
    condensed_dual_mulliken = safe(computed_data.results.wavefunction.condensed_dual_mulliken)
    
    # Skip if no data
    if (
        len(condensed_fplus_hirshfeld) == 0
        and len(condensed_fminus_hirshfeld) == 0
        and len(condensed_fplus_mulliken) == 0
        and len(condensed_fminus_mulliken) == 0
    ):
        return False

    render_fukui_table(
        section,
        atoms_Z,
        condensed_fplus_hirshfeld,
        condensed_fminus_hirshfeld,
        condensed_dual_hirshfeld,
        "Hirshfeld"
    )
    
    render_fukui_table(
        section,
        atoms_Z,
        condensed_fplus_mulliken,
        condensed_fminus_mulliken,
        condensed_dual_mulliken,
        "Mulliken"
    )
    
    return True


def render_fukui_functions(section: Container, output_dir: str, computed_data: ComputedData, layout: str, *,
                           colors: SurfaceColors, pictures: PictureManifest) -> bool:
    """Pictures of the Fukui functions and of the dual descriptor in one grid: F+, F- and
    the dual descriptor side by side when the molecule needs only one view, otherwise one row
    each with its two views.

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
    
    isContentAdded = False
        
    # Figures of the Fukui functions and of the dual descriptor, side by side in one grid.
    # Why (27/11/2026, Thomas Cauchy): F+ and F- were side by side and the dual descriptor in a
    # second figure; the three are read together. Three cells per row are 59 mm wide, cropped
    # to the molecule (trim_option), which stays readable for large molecules since these
    # pictures carry no labels. The second view (_cam2), when the molecule needs one
    # (utility_services.camera), puts each function on its own row with its two views.
    has = pictures.drawn
    cells = []
    for name, label in ((fukui_picture("f_plus"), "F+ (electrophilic sites)"),
                        (fukui_picture("f_minus"), "F- (nucleophilic sites)"),
                        (dual_descriptor_picture(), "Dual descriptor")):
        if has(name):
            name2 = second_view(name)
            cells.append(([name] + ([name2] if has(name2) else []), escape_latex(label) + isovalue_label(name, pictures)))
    if cells:
        two_views = any(len(pngs) == 2 for pngs, _ in cells)
        positive, negative = color_of('fukui', 'positive', colors=colors), color_of('fukui', 'negative', colors=colors)
        figure_grid(section, cells, 1 if two_views else 3, max_width=0.7 if two_views else None, escapeCaption=False,
                    caption=escape_latex("Fukui functions and dual descriptor"
                                         + (", from two points of view" if two_views else "") + ". "
                                         f"F+ and F-: the {positive} regions are the most electrophilic (F+) and the "
                                         f"most nucleophilic (F-) sites. Dual descriptor: electrophilic and nucleophilic "
                                         f"regions correspond to {positive} and {negative} surfaces. "
                                         "Fukui functions: finite differences of the densities of the ions (Parr and "
                                         "Yang, J. Am. Chem. Soc. 1984, 106, 4049, doi:10.1021/ja00326a036); dual "
                                         "descriptor f+ - f- (Morell et al., J. Phys. Chem. A 2005, 109, 205, "
                                         "doi:10.1021/jp046577a). ")
                    + isovalue_rule_text("fukui", pictures), output_dir=output_dir)
        isContentAdded = True
    
    return isContentAdded


def fill_reactivity_section(doc: Document, output_dir: str, computed_data: ComputedData, layout: str,
                            config_output: OutputInclude, *, colors: SurfaceColors, pictures: PictureManifest) -> None:
    
    """Reactivity section: conceptual DFT indices, condensed and 3D Fukui functions."""
    section = Section('REACTIVITY')
    
    added_CDFT_global_indices = False
    added_condensed_fukui_functions = False
    added_fukui_functions = False
    
    # CDFT_indices: what needs no grid, global indices and condensed Fukui functions, computed
    # together (data_enrichment.reactivity.compute_CDFT_global_indices). The condensed tables were
    # under fukui_functions until 04/12/2026, so CDFT_indices: false lost them (review finding
    # 1.8); fukui_functions: true now switches CDFT_indices on (config.ReactivityInclude).
    if config_output.reactivity.CDFT_indices:
        added_CDFT_global_indices = render_CDFT_global_indices(section, computed_data, layout)
        added_condensed_fukui_functions = render_condensed_fukui_functions(section, computed_data)

    if config_output.reactivity.fukui_functions:
        # 3D Fukui functions and dual descriptor (grids)
        added_fukui_functions = render_fukui_functions(section, output_dir, computed_data, layout, colors=colors,
                                                       pictures=pictures)
    
    if (
        added_CDFT_global_indices
        or added_condensed_fukui_functions
        or added_fukui_functions
    ):
        doc.append(section)
