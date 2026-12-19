"""Layout helpers of the PDF report shared by the sections: figures and grids of pictures, picture
trimming, long tables, captions, colours of the surfaces, the empty document, and the formatting
of values used by several sections.

Moved from generate_report.py, unchanged (step 6 of the review, 04/12/2026).
"""

import os
import re
from collections.abc import Sequence
from pylatex import Document, LargeText
from pylatex.base_classes import Container
from pylatex.utils import bold, NoEscape, escape_latex
from pylatex.package import Package
from pylatex.table import Tabularx
from quchemreport.data_enrichment.isovalues import ORBITAL_KINDS
from quchemreport.utility_services.picture_manifest import PictureManifest
from quchemreport.utility_services.computed_data import config_logfile
from quchemreport.utility_services.settings import SurfaceColors
from quchemreport.utility_services.naming import spin_letter, state_label, state_number


# Paragraph column without justification (needs the array package): the justified lists of
# log files were stretched with large spaces and hyphenated (SP-plus.log)
RAGGED = r">{\raggedright\arraybackslash}p"


# Paragraph column centred. Tables: first column as before, the others centred (Thomas
# Cauchy, 27/11/2026); the two-column "label: value" lists stay left-aligned.
CENTERED = r">{\centering\arraybackslash}p"


# Margin kept around the drawn part of a picture by trim_option, fraction of the picture side.
TRIM_MARGIN = 0.03


def content_box(names: Sequence[str], output_dir: str) -> tuple[int, int, int, int, int, int, float] | None:
    """Union (left, top, right, bottom, width, height, dpi) of the non-white parts of the
    pictures (same size), or None (missing picture, different sizes, nothing drawn)."""
    from PIL import Image
    box, size, dpi = None, None, 72.0
    for name in names:
        path = os.path.join(output_dir, name)
        if not os.path.isfile(path):
            return None
        with Image.open(path) as im:
            if size is not None and im.size != size:
                return None
            size = im.size
            dpi = float((im.info.get("dpi") or (72.0, 72.0))[0]) or 72.0
            drawn = im.convert("L").point(lambda v: 255 if v < 250 else 0).getbbox()
        if drawn is None:
            continue
        box = drawn if box is None else (min(box[0], drawn[0]), min(box[1], drawn[1]),
                                         max(box[2], drawn[2]), max(box[3], drawn[3]))
    if box is None:
        return None
    return (*box, *size, dpi)


def trim_option(names: Sequence[str], output_dir: str) -> str:
    """Options ``,trim=...,clip`` of \\includegraphics that cut the same white border off
    all the pictures given (the cells of one grid keep the same proportions), with a margin of
    TRIM_MARGIN; "" when the pictures cannot be read.

    Why (27/11/2026, Thomas Cauchy): the 3D pictures are square and framed on the largest
    dimension of the molecule, so an elongated molecule leaves a white band above and below
    (acetone topology: 57 % of the height drawn). The picture files are kept whole (used for
    talks and papers); only their place in the report is cropped.

    Parameters
    ----------
    names : sequence of str
        Names of the pictures in the report folder.
    output_dir : str
        Folder containing the pictures.

    Returns
    -------
    str
        LaTeX trim options in big points, or an empty string.
    """
    box = content_box(names, output_dir)
    if box is None:
        return ""
    left, top, right, bottom, width, height, dpi = box
    m = TRIM_MARGIN * max(width, height)
    bp = 72.0 / dpi
    cut = [max(0.0, left - m), max(0.0, height - bottom - m), max(0.0, width - right - m), max(0.0, top - m)]
    return ",trim=" + " ".join(f"{c * bp:.1f}bp" for c in cut) + ",clip"


def trimmed_ratio(names: Sequence[str], output_dir: str) -> float:
    """Height / width of the pictures once cropped by trim_option (1 if not cropped)."""
    box = content_box(names, output_dir)
    if box is None:
        return 1.0
    left, top, right, bottom, width, height, _ = box
    m = TRIM_MARGIN * max(width, height)
    w = min(width, right + m) - max(0.0, left - m)
    h = min(height, bottom + m) - max(0.0, top - m)
    return h / w


class Xltabular(Tabularx):
    """xltabular environment: a longtable (page breaks) of fixed total width with X columns."""
    _latex_name = "xltabular"
    packages = [Package("xltabular")]


def figure_one_col(doc: Container, nomPng: str, taillePng: str = "7cm",
                   caption: str = "Figure", escapeCaption: bool = True, *, output_dir: str) -> None:
    """Add a centred figure with one picture.

    Parameters
    ----------
    doc : pylatex container
    nomPng : str
        Picture file, relative to the output folder.
    taillePng : str, optional
        LaTeX width.
    caption : str, optional
    escapeCaption : bool, optional
        Escape the LaTeX special characters of the caption.
    output_dir : str
        Folder containing the picture to crop.
    """
    if escapeCaption:
        caption = escape_latex(caption)
    
    doc.append(NoEscape(r'\begin{figure}[H]'))
    doc.append(NoEscape(r'\begin{center}'))
    doc.append(NoEscape(r'\includegraphics[width='+taillePng+trim_option([nomPng], output_dir)+']{'+nomPng+'}'))
    doc.append(NoEscape(r'\end{center}'))
    doc.append(NoEscape(r'\vspace{-5mm}'))
    doc.append(NoEscape(r'\caption{' + caption + '}'))
    doc.append(NoEscape(r'\end{figure}'))


# Height kept for the pictures of one grid figure (A4, 15 mm margins: the text block is about
# 250 mm high; the rest is left for the caption so that a figure never exceeds a page).
GRID_MAX_HEIGHT_MM = 190


TEXT_WIDTH_MM = 180


# Label of a picture whose field is zero (no surface), by kind
ZERO_FIELD_NAMES = {"transition_density": "zero transition density", "EDD": "zero density difference",
                    "MO": "zero orbital", "NTO": "zero orbital", "fukui": "zero function"}


def zero_field_pictures(names: Sequence[str], pictures: PictureManifest) -> list[str]:
    """Pictures among `names` whose field is zero (drawn without surface)."""
    return [p for p in names
            if getattr(pictures.isovalues.get(os.path.basename(p)), "mode", None) == "zero"]


def isovalue_rule_text(kind: str, pictures: PictureManifest) -> str:
    """Sentence (LaTeX) of a caption giving the iso-value rule of a kind of picture (MO, NTO,
    EDD, transition_density, fukui), e.g. "Surfaces at +/-0.05 bohr^-3/2, or at the value enclosing
    30 % (80 %) of psi^2 when 0.05 encloses less (more); under each picture, its iso-value and the
    share of psi^2 it encloses." See data_enrichment.isovalues (decision of 08/12/2026)."""
    rule = pictures.rules[kind]
    weight = r"$\psi^2$" if kind in ORBITAL_KINDS else r"$|f|$"
    unit = r"bohr$^{-3/2}$" if kind in ORBITAL_KINDS else r"e/bohr$^{3}$"
    value = f"{rule.value:g}"
    percent = r"\,\%"
    text = r"Surfaces at $\pm$" + f"{value} {unit}"
    low, high = rule.min_share > 0, rule.max_share < 1
    if low and high:
        text += (f", or at the value enclosing {100 * rule.min_share:g}{percent} ({100 * rule.max_share:g}{percent}) "
                 f"of {weight} when {value} encloses less (more)")
    elif low or high:
        share, side = (rule.min_share, "less") if low else (rule.max_share, "more")
        text += f", or at the value enclosing {100 * share:g}{percent} of {weight} when {value} encloses {side}"
    return text + f"; under each picture, its iso-value and the share of {weight} it encloses."


def isovalue_label(picture: str, pictures: PictureManifest, prefix: str = "") -> str:
    r"""Iso-value and enclosed share of a picture for its label in a grid (LaTeX), e.g.
    " ($\pm$0.0218, 50\,\%)", with prefix (LaTeX) before the value to tell two pictures of
    a cell apart ("hole: "); " (zero transition density)" for a zero field (no surface,
    data_enrichment.isovalues, parameters.ZERO_FIELD); empty for a picture not drawn in this run."""
    iso = pictures.isovalues.get(os.path.basename(picture))
    if iso is not None and iso.mode == "zero":
        return " (" + prefix + ZERO_FIELD_NAMES.get(iso.kind, "zero field") + ")"
    if iso is None or iso.value is None:
        return ""
    return " (" + prefix + r"$\pm$" + f"{iso.value:.3g}, {100 * iso.share:.0f}" + r"\,\%)"


def color_of(kind: str, sign: str, capital: bool = False, *, colors: SurfaceColors) -> str:
    """Name of the positive or negative surface colour of kind (MO, EDD, fukui, NTO) for the
    captions. Using the same SurfaceColors as the renderer keeps captions in sync with the
    pictures. Not escaped: the captions are."""
    name = colors.names[kind][sign]
    return name[:1].upper() + name[1:] if capital else name


def figure_grid(doc: Container, cells: Sequence[tuple[list[str], str]], ncol: int, caption: str,
                escapeCaption: bool = True, max_width: float | None = None, *, output_dir: str) -> None:
    """Add the pictures of several states or orbitals as a grid, with one label under each cell.

    Replaces one figure per picture (a third of a page each): the 10 density differences and
    the 11 NTO pairs of the acetone test series took 9 pages, against 3 with the grid. Each
    cell holds one picture, or two side by side (two views, alpha/beta, hole/electron). A
    grid taller than GRID_MAX_HEIGHT_MM is split into several figures, the next ones with
    "(continued)" in the caption, so that the cells are not cut by a page break. Any list of
    cells is accepted: the states shown are the ones whose pictures exist.

    The pictures all have the same size: a cell is as wide as its number of pictures, and the
    cells are put on a row while they fit (a row holds ncol cells of the largest one). Why
    (27/11/2026): the transition densities of a state seen from two points of view (4 pictures)
    put the grid at one state per row, and the states with one view (2 pictures) then took the
    whole width, at twice the size; the caption overflowed onto the page footer.

    Parameters
    ----------
    doc : pylatex container
    cells : list of (list of str, str)
        Picture files (relative to the output folder) and label of each cell; the label is
        LaTeX code (escape it before).
    ncol : int
        Cells per row.
    caption : str
    escapeCaption : bool, optional
        Escape the LaTeX special characters of the caption.
    max_width : float, optional
        Largest width of a cell, as a fraction of the text width (the orbitals are kept at
        about the 7 cm of the former single figures instead of half the page).
    output_dir : str
        Folder containing the pictures to crop.
    """
    if not cells:
        return
    if escapeCaption:
        caption = escape_latex(caption)
    gap = 0.01
    # rounded down: 3 x 0.327 + 2 x 0.01 exceeded the line and left 2 cells per row
    width = int(1000 * (1.0 - gap * (ncol - 1)) / ncol) / 1000
    if max_width is not None:
        width = min(width, max_width)
    n_pictures = max(len(pngs) for pngs, _ in cells)
    # the same crop for all the pictures of the grid (trim_option): aligned rows
    all_pngs = [p for pngs, _ in cells for p in pngs]
    trim = trim_option(all_pngs, output_dir)
    ratio = trimmed_ratio(all_pngs, output_dir) if trim else 1.0
    # height of a row = height of a picture + label (3.5 mm per extra line of label: \newline)
    extra_lines = max(str(label).count(r"\newline") for _, label in cells)
    row_mm = TEXT_WIDTH_MM * width / n_pictures * ratio + 6 + 3.5 * extra_lines
    rows_per_figure = max(1, int(GRID_MAX_HEIGHT_MM // row_mm))
    # rows: cells of len(pngs) pictures, ncol * n_pictures pictures per row
    rows, current, used = [], [], 0
    for cell in cells:
        n = len(cell[0])
        if current and used + n > ncol * n_pictures:
            rows.append(current)
            current, used = [], 0
        current.append(cell)
        used += n
    if current:
        rows.append(current)
    chunks = [rows[i:i + rows_per_figure] for i in range(0, len(rows), rows_per_figure)]
    for c, chunk in enumerate(chunks):
        doc.append(NoEscape(r'\begin{figure}[H]'))
        doc.append(NoEscape(r'\centering'))
        for r, row in enumerate(chunk):
            if r:
                doc.append(NoEscape(r'\\[2mm]'))
            for k, (pngs, label) in enumerate(row):
                if k:
                    doc.append(NoEscape(r'\hspace{' + f'{gap}' + r'\textwidth}%'))
                n = len(pngs)
                # width of n pictures of the grid, with the gaps between cells it replaces
                cell_width = width * n / n_pictures + gap * (n / n_pictures - 1) if n < n_pictures else width
                cell_width = int(1000 * cell_width) / 1000
                sub = 1.0 / n
                doc.append(NoEscape(r'\begin{minipage}[t]{' + f'{cell_width:.3f}' + r'\textwidth}\centering'))
                doc.append(NoEscape(''.join(r'\includegraphics[width=' + f'{sub:.3f}' + r'\linewidth' + trim + ']{' + p + '}'
                                            for p in pngs) + '%'))
                doc.append(NoEscape(r'\\[-1mm]{\footnotesize ' + label + '}'))
                doc.append(NoEscape(r'\end{minipage}%'))  # % : no space between the cells
        doc.append(NoEscape(r'\caption{' + (continued_caption(caption) if c else caption) + '}'))
        doc.append(NoEscape(r'\end{figure}'))


def continued_caption(caption):
    """Caption of the next figures of a grid split by figure_grid: the first sentence of the
    caption and its source, with "(continued)". Why (27/11/2026): the whole caption was repeated,
    up to 13 lines for the transition densities of a chiral molecule, often on the same page."""
    first = caption.split(". ", 1)[0].rstrip(".")
    source = caption[caption.rfind("(Source:"):] if "(Source:" in caption else ""
    return first + ". " + (source + " " if source else "") + "(continued)"


def sanitize_filename(name: str) -> str:
    """Name usable in a file name: characters other than letters, digits, _ and - become _."""
    return re.sub(r'[^A-Za-z0-9_-]+', '_', name)


def generate_empty_document(layout):
    """Empty LaTeX document with the packages, page style and title of the report.

    Parameters
    ----------
    layout : str
        full or minimal (output.layout): the full report has the coloured layout.

    Returns
    -------
    pylatex Document
    """
    doc = Document(documentclass="article",font_size='small',geometry_options='a4paper, left=15mm, right=15mm, top=15mm, bottom=15mm')
    # packages
    doc.packages.append(NoEscape(r'\usepackage{xcolor}'))
    doc.packages.append(NoEscape(r'\usepackage{longtable}'))
    # array: ragged-right paragraph columns (>{\raggedright\arraybackslash}p{}), the justified
    # lists of log files were stretched with large spaces
    doc.packages.append(NoEscape(r'\usepackage{array}'))
    doc.packages.append(NoEscape(r'\usepackage{graphicx}'))
    
    # Add 'float' to force figures at exact positions with [H].
    # If space is lacking, LaTeX moves them to the next page, preserving order.
    doc.packages.append(NoEscape(r'\usepackage{float}'))
    doc.packages.append(NoEscape(r'\usepackage{placeins}'))
    
    # For full report, definition of an original layout. 
    if layout == 'full': 
        doc.packages.append(NoEscape(r'\usepackage{titlesec}'))
        doc.packages.append(Package('datetime'))
        doc.packages.append(NoEscape(r'\usepackage{extramarks}'))
        doc.packages.append(NoEscape(r'\usepackage{fancyhdr}'))
        doc.packages.append(NoEscape(r'\pagestyle{fancy}'))
        doc.packages.append(NoEscape(r'\fancyhf{}'))
        # define header / footer texts
        doc.packages.append(NoEscape(r'\lhead{MOLECULAR CALCULATION REPORT}'))
        doc.packages.append(NoEscape(r'\rhead{Generated by quchemreport}'))
        doc.packages.append(NoEscape(r'\lfoot{\today ~  \currenttime}'))
        doc.packages.append(NoEscape(r'\rfoot{Page \thepage}'))
        doc.packages.append(NoEscape(r'\cfoot{}'))
        # redefine rules for header / footer
        doc.packages.append(NoEscape(r'\renewcommand\headrulewidth{0.4pt}'))
        doc.packages.append(NoEscape(r'\renewcommand\footrulewidth{0.4pt}'))
        # redefine section
        doc.packages.append(NoEscape(r'\definecolor{ufrblue}{RGB}{0,161,140}'))
        doc.packages.append(NoEscape(r'\definecolor{bordeau}{RGB}{125,31,31}'))
        doc.packages.append(NoEscape(r'\titleformat{name=\section}[block]{\sc\large}{}{0pt}{\colorsection}'))
        doc.packages.append(NoEscape(r'\titlespacing{\section}{0pt}{\baselineskip}{2pt}'))
        doc.packages.append(NoEscape(r'\titlespacing{\subsection}{4pt}{\baselineskip}{0pt}'))
        doc.packages.append(NoEscape(r'\newcommand{\colorsection}[1]{'
                                        +r'\colorbox{ufrblue}{\parbox{\dimexpr\textwidth-2\fboxsep}{\textcolor{white}{'
                                        +r'\textbf{{\thesection.\ #1}}}}}}'))
        
    # For non full report, definition of a simple Title. 
    # SI mode is more suitable to conversion to word for supp Info generation. 
    if layout != 'full': 
        doc.append(NoEscape(r'\begin{center}'))
        doc.append(LargeText(bold("Molecular Calculation Report generated by quchemreport \n")))
        doc.append(NoEscape(r'\today '))
        doc.append(NoEscape(r'\end{center}'))
        
    return doc


def render_grouped_values_with_logs(table, label, values, log_files, ref_id, table_col):
    """Table row of a computational detail, grouping the log files by value.

    A single value is written alone; several values are written in bold with their log
    files, the value of the reference first.

    Parameters
    ----------
    table : pylatex table
    label : str
        First column.
    values : list
        One value per model (None values are skipped).
    log_files : list of str
    ref_id : int
        Index of the reference model.
    table_col : int
        Number of columns of the table.
    """
    grouped = []  # liste de tuples (valeur, [logs])

    for val, log in zip(values, log_files):
        
        if val is None:
            continue

        # Chercher si une valeur équivalente existe déjà
        for entry in grouped:
            if val == entry[0]:  # comparaison par égalité
                entry[1].append(log)
                break
        else:
            grouped.append([val, [log]])  # nouvelle entrée

    if not grouped:
        return
    
    # Display only a single value if it’s the same across all log files
    if len(grouped) == 1:
        val = grouped[0][0]
        row = [label, f"{val}"]
        row += [''] * (table_col - len(row))
        table.add_row(row)
        return

    ref_value = values[ref_id]
    grouped_entries = []

    # Display the reference value first if present
    if ref_value is not None:
        for val, logs in grouped:
            if val == ref_value:
                log_str = ', '.join(escape_latex(str(log)) for log in logs)
                grouped_entries.append(f"\\textbf{{{val}}} ({log_str})")
                break

    # Add other values
    grouped_entries += [
        f"\\textbf{{{val}}} ({', '.join(escape_latex(str(log)) for log in logs)})"
        for val, logs in grouped
        if val != ref_value
    ]

    # Add row to the table
    row = [label, NoEscape('; '.join(grouped_entries))]
    row += [''] * (table_col - len(row))
    table.add_row(row)
    table.add_row([''] * table_col)


def imaginary_frequencies(freqs):
    """Imaginary frequencies (negative values in cclib), in cm-1."""
    return [f for f in (freqs or []) if f is not None and f < 0]


def frequency_scaling(thermochemistry, printed) -> str:
    """Words for the frequency scale factors a program applied (cclib metadata thermochemistry_frequency_scale_factor and
    vibfreqs_scale_factor; F-SCI-5, 19/12/2026): to the thermochemistry, and to the frequencies it printed.

    Why: Gaussian (Freq=ReadIsotopes) scales the frequencies of its thermochemistry only and prints them unscaled; ORCA
    (ScalFreq) scales both. A zero-point energy, an enthalpy or a free energy is compared with another only at the same
    factor, so the report states it wherever these values appear (thermochemistry table, 0-0 energy, IR table).
    """
    if thermochemistry is None:
        return "frequency scale factor not printed by the program"
    if thermochemistry == 1.0 and printed in (1.0, None):
        return "frequencies not scaled"
    if printed == thermochemistry:
        return f"frequencies scaled by {thermochemistry:g} by the program, in the thermochemistry and in the frequencies printed"
    if printed in (1.0, None):
        return (f"frequencies scaled by {thermochemistry:g} by the program for the thermochemistry"
                + (" (the frequencies printed are not scaled)" if printed == 1.0 else ""))
    return (f"frequencies scaled by {thermochemistry:g} by the program for the thermochemistry and by {printed:g} in the "
            f"frequencies printed")


def format_imaginary(freqs):
    """Imaginary frequencies as text: ``1157.2i, 830.2i``."""
    return ", ".join("%.1fi" % abs(f) for f in freqs)


def optimized_state_name(computed_data, config, i):
    """S1, T1... of the state optimized in log i (opt_es), or None."""
    es_number = config_logfile(config, computed_data, i).excited_state_number
    if es_number is None:
        return None
    # S1/T1 as in the tables ("State 1" did not say which multiplicity)
    et_sym_i = computed_data.results.excited_states.et_sym[i]
    if et_sym_i and es_number <= len(et_sym_i) and spin_letter(et_sym_i[es_number - 1]):
        name = state_label(et_sym_i, es_number - 1)
        if state_number(et_sym_i, es_number - 1) != es_number:
            name += f" (state {es_number} of the log)"
        return name
    return f"State {es_number}"


def fmt_signed(x, digits):
    """x with the given decimals, without the "-0.0000" of tiny negative values."""
    text = f"{x:.{digits}f}"
    return text.lstrip("-") if float(text) == 0 else text
