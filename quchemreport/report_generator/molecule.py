"""Report sections: the molecule (identification, topology, representations) and the atomic
coordinates.

Moved from generate_report.py, unchanged (step 6 of the review, 04/12/2026).
"""

import os
import numpy as np
from pylatex import Section, MultiColumn,Tabular, LongTable
from pylatex.utils import NoEscape
from cclib.parser.utils import PeriodicTable
from quchemreport.config.config import OutputInclude
from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.report_generator.layout import RAGGED, figure_grid, figure_one_col, reference_first
from quchemreport.utility_services.naming import ground_state_dipole_picture, second_view, topology_picture
from quchemreport.utility_services import messages


def render_reference_molecule_representation(section, output_dir, computed_data: ComputedData,
                                       dipole_convention: str = "physics"):
    """Topology picture of the reference, at the top of the molecule section, with the picture of
    its ground-state dipole moment beside it when there is one (option
    output.include.molecule.ground_state_dipole, drawn with dipole_convention).

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    ref_id = computed_data.metadata.ref_log_file_idx
    log_file = computed_data.metadata.log_files[ref_id]
    
    nomPng = topology_picture(ref_id)
    
    if ( not os.path.isfile(output_dir + nomPng) ):
        messages.warning(f"picture {nomPng} not found in {output_dir}: no picture of the molecule (reference "
                         f"{log_file}) in the report.")
        return False
    
    dipole_png = ground_state_dipole_picture(ref_id)
    if os.path.isfile(output_dir + dipole_png):
        topology_and_dipole_figure(section, output_dir, nomPng, dipole_png,
                                   gsdip_caption(computed_data, ref_id, dipole_convention),
                                   f"(Source: {log_file})")
    else:
        topology_figure(section, output_dir, nomPng, f"(Source: {log_file})")
    return True


# Origin of the dipole moment of each program, for the caption of the dipole picture (the dipole
# of an ion depends on it). Gaussian: the origin of its coordinates (cclib moments[0] = 0), the
# centre of nuclear charges in the standard orientation; ORCA: the centre of mass by default, read
# by cclib since 8cdeef63 (06/12/2026).
DIPOLE_ORIGIN = ("the origin of the coordinates of the program (Gaussian: the centre of nuclear charges in "
                 "its standard orientation; ORCA: the centre of mass)")


def gsdip_caption(computed_data: ComputedData, ref_id: int, convention: str) -> str:
    """Caption of the ground-state dipole picture: |mu|, the direction of the arrow (convention),
    its origin and, for an ion, why the arrow depends on it (Thomas Cauchy's decision of
    06/12/2026)."""
    moments = computed_data.results.wavefunction.moments[ref_id]
    norm = sum(x * x for x in moments[1]) ** 0.5
    direction = ("from the negative to the positive end (physics convention, the vector printed by the program)"
                 if convention == "physics" else
                 "from the positive to the negative end (chemistry convention)")
    text = (f"Ground-state dipole moment, {norm:.2f} D, drawn {direction}, 1 D = 1 bohr, centred on "
            f"{DIPOLE_ORIGIN}.")
    charges = computed_data.molecule.charges
    charge = charges[ref_id] if charges is not None and ref_id < len(charges) else 0
    if charge:
        text += (" For an ion the dipole moment depends on this origin: the arrow is not a property of "
                 "the molecule alone.")
    return text


def topology_and_dipole_figure(doc, output_dir, topology_png, dipole_png, dipole_caption, source):
    """Topology picture and ground-state dipole picture side by side (their second views too)."""
    cells = []
    for png, label in ((topology_png, "Atom numbering"), (dipole_png, "Ground-state dipole")):
        second = second_view(png)
        cells.append(([png, second] if os.path.isfile(output_dir + second) else [png], label))
    figure_grid(doc, cells, 2, max_width=0.8,
                caption=f"Chemical structure diagram with atomic numbering (left). {dipole_caption} {source}",
                output_dir=output_dir)


def topology_figure(doc, output_dir, nomPng, source):
    """Molecule picture with the atom numbers, and its second view when there is one."""
    nomPng2 = second_view(nomPng)
    caption = "Chemical structure diagram with atomic numbering"
    if os.path.isfile(output_dir + nomPng2):
        figure_grid(doc, [([nomPng, nomPng2], "")], 1, max_width=0.8,
                    caption=f"{caption} (two points of view). {source}", output_dir=output_dir)
    else:
        figure_one_col(doc, nomPng, caption=f"{caption}. {source}", output_dir=output_dir)


def render_molecule_identification(section, computed_data: ComputedData, designated_name, report_type):
    
    """Table identifying the molecule: name, formula, charge, multiplicity, mass, InChI...
    (always shown since 06/12/2026).


    Returns
    -------
    bool
        Whether something was added to the section.
    """
    with section.create(LongTable("p{0.2\\textwidth} " + RAGGED + "{0.76\\textwidth}")) as mol_table:

        log_files = computed_data.metadata.log_files
        charges = computed_data.molecule.charges
        multiplicities = computed_data.molecule.multiplicity
        monoisotopic_mass = computed_data.molecule.monoisotopic_mass
        inchi = (computed_data.molecule.inchi).rstrip().split("=")[-1] if computed_data.molecule.inchi else None
        smiles = computed_data.molecule.smiles
        
        # No data to display
        if (
            log_files is None
            and charges is None
            and multiplicities is None
            and monoisotopic_mass is None
            and inchi is None
            and smiles is None
        ):
            return False
        
        # Render the corresponding Designated Name 
        if designated_name:
            mol_table.add_row(['Designated Name', designated_name ])
        
        # Render the corresponding formula (unique value due to uniformity check)
        if computed_data.molecule.formula != None: 
            mol_table.add_row(['Formula', computed_data.molecule.formula])
        
        # No charge and multiplicity here: those of every log are in the table of the log files
        # (logfile_rows), since 27/11/2026
        
        # For full report, more data will be printed 
        if report_type == 'full': 
            if monoisotopic_mass is not None:
                mol_table.add_row(['Monoisotopic mass', "%.5f Da" % monoisotopic_mass])

            if inchi is not None:
                mol_table.add_row(['InChI'  , inchi ])
            elif computed_data.molecule.identifiers_note:
                # Bond orders not found (radical, ion, metal): say why rather than print nothing
                mol_table.add_row(['InChI, SMILES', "not determined from the geometry: "
                                   + computed_data.molecule.identifiers_note])

            # TODO : IS IT BETTER TO JUST TRUNCATE THE SMILES IF TOO LONG ?
            if (
                smiles is not None
                and (len(smiles) < 80)
            ):
                mol_table.add_row(['SMILES' , smiles ])
                
    return True


def render_atomic_coordinates_table(doc, atoms, atoms_Z, log_file: str, table_title: str):
    """Table of Cartesian coordinates, printed in pm (given in Angstrom).

    Parameters
    ----------
    doc : pylatex container
    atoms : list of float
        Flat coordinates.
    atoms_Z : list of int
    log_file : str
        Source written under the title.
    table_title : str
    """
    doc.append(NoEscape(r'\begin{footnotesize}'))
    doc.append(NoEscape(r'\begin{center}'))

    # tabular for the small molecules: a longtable left its title alone at the bottom of a page
    table_class = Tabular if len(atoms) <= 40 else LongTable
    with doc.create(table_class('p{0.5cm}rcccp{0.5cm}')) as table:
        table.add_row(
            [MultiColumn(6, align='c', data=table_title)]
        )
        table.add_row(
            # paragraph column: the list of the models at the same geometry would widen the table
            [MultiColumn(6, align=NoEscape('p{6.5cm}'), data=f"Source: {log_file}")]
        )
        table.add_hline()
        table.add_row([
            "",
            MultiColumn(1, align='c', data='Atom'),
            MultiColumn(1, align='c', data='X'),
            MultiColumn(1, align='c', data='Y'),
            MultiColumn(1, align='c', data='Z'),
            ""
        ])
        table.add_hline()

        # pm with 2 decimals = the 4 decimals in Angstrom of the former tables
        for j, coord in enumerate(atoms):
            table.add_row([
                "",
                PeriodicTable().element[atoms_Z[j]],
                f"{100 * coord[0]:.2f}",
                f"{100 * coord[1]:.2f}",
                f"{100 * coord[2]:.2f}",
                ""
            ])

        table.add_hline()

    doc.append(NoEscape(r'\end{center}'))
    doc.append(NoEscape(r'\end{footnotesize}'))


def coordinates_title(computed_data, log_idx):
    """Title of a coordinates table, which says when the optimization did not converge."""
    if computed_data.results.geometry.OPT_DONE[log_idx] is False:
        return "Table. Last cartesian atomic coordinates in pm (optimization NOT converged)"
    return "Table. Converged cartesian atomic coordinates in pm"


# Two geometries share one table when no coordinate differs by more than this (Angstrom): the
# tables print 4 decimals. Looser than parameters.SAME_GEOMETRY_ATOL (1e-4, the same geometry
# for the grids), on purpose: here only the printed numbers matter.
SAME_GEOMETRY_TOL = 5e-4


def geometry_groups(computed_data):
    """Models grouped by geometry, the group of the reference first.

    Only the reference geometry and the geometries that differ from it (optimizations of
    ions or excited states) are worth a table: the frequency, TD and single-point models
    computed at the reference geometry repeated the same table (nine tables for the acetone
    test series instead of three). Models with the same geometry share one table.

    Returns
    -------
    list of (numpy.ndarray, list of int)
        Coordinates (n_atoms x 3) and the indexes of the models with these coordinates.
    """
    ref_id = computed_data.metadata.ref_log_file_idx
    all_atoms = computed_data.results.geometry.elements_3D_coords
    order = reference_first(len(all_atoms), ref_id)
    groups = []
    for i in order:
        if all_atoms[i] is None or computed_data.molecule.atoms_Z[i] is None:
            continue
        atoms = np.array(all_atoms[i], dtype=float).reshape((-1, 3))
        for coords, members in groups:
            if coords.shape == atoms.shape and np.max(np.abs(coords - atoms)) <= SAME_GEOMETRY_TOL:
                members.append(i)
                break
        else:
            groups.append((atoms, [i]))
    return groups


def render_coordinates_group(doc, computed_data, coords, members):
    """Coordinate table of one geometry group (see geometry_groups), with all its sources."""
    log_files = computed_data.metadata.log_files
    first = members[0]
    sources = log_files[first]
    if len(members) > 1:
        sources += " (same geometry: " + ", ".join(log_files[i] for i in members[1:]) + ")"
    render_atomic_coordinates_table(
        doc=doc,
        atoms=coords,
        atoms_Z=computed_data.molecule.atoms_Z[first],
        log_file=sources,
        table_title=coordinates_title(computed_data, first),
    )


def fill_molecule_section(doc, output_dir, computed_data: ComputedData, designated_name, report_type, config_output: OutputInclude,
                          dipole_convention: str = "physics"):
    """Molecule section: topology picture, identification and coordinates of the reference."""
    section = Section('MOLECULE')
    
    added_ref_molecule = False
    added_mol_identification = False
    added_atomic_oordinates = False
    
    if config_output.molecule.molecule_representation:
        added_ref_molecule = render_reference_molecule_representation(section, output_dir, computed_data,
                                                                dipole_convention)
    
    # Always shown since 06/12/2026 (review step 12): it depended on a non-empty
    # molecule_identification list, whose tags were ignored (all of the 410 user YAML files
    # scanned had a non-empty list, so no report changes)
    added_mol_identification = render_molecule_identification(section, computed_data, designated_name, report_type)
        
    # All the coordinates are in the last section (fill_atomic_coordinates_section), the
    # reference first. Why (27/11/2026, Thomas Cauchy): the reference was in this section for
    # fewer than 15 atoms and the other geometries at the end, which split them, and a large
    # table at the top of the report pushed the results back.

    if (
        added_ref_molecule
        or added_mol_identification
        or added_atomic_oordinates
    ):
        doc.append(section)


def fill_additional_molecule_representations_section(doc, computed_data: ComputedData):
    """Section of the topology pictures of the models whose topology differs from the reference."""
    ref_id = computed_data.metadata.ref_log_file_idx
    output_dir = computed_data.metadata.output_dir
    log_files = computed_data.metadata.log_files
    topology_groups = computed_data.derived.molecule.topology_groups
    
    if topology_groups is None:
        return
    
    # Skip if no other molecule representations than the reference
    if all((group is None or ref_id in group) for group in topology_groups):
        return
    
    with doc.create(Section('ADDITIONAL MOLECULE REPRESENTATION')):
    
        for i,_ in enumerate(log_files):
            group = topology_groups[i]
            
            # Skip if no data
            if group is None:
                continue
            
            log_idx = group[0]
            
            # Skip the molecule representation of the reference since it's done in the molecule section
            if (log_idx == ref_id):
                continue
            
            nomPng = topology_picture(log_idx)
            
            if ( not os.path.isfile(output_dir + nomPng) ):
                messages.warning(f"picture {nomPng} not found in {output_dir}: no picture of the molecule "
                                 "for this geometry in the report.")
                return
            
            sources = ', '.join([log_files[i] for i in group])
            topology_figure(doc, output_dir, nomPng, f"(Source: {sources})")


def render_atomic_coordinates(doc, computed_data: ComputedData):
    """Coordinate tables of the distinct geometries, the reference first."""
    for coords, members in geometry_groups(computed_data):
        render_coordinates_group(doc, computed_data, coords, members)


def fill_atomic_coordinates_section(doc, computed_data: ComputedData):
    """Final section of the atomic coordinates: the distinct geometries (see geometry_groups)."""
    if not geometry_groups(computed_data):
        return

    with doc.create(Section('ATOMIC COORDINATES')):
        render_atomic_coordinates(doc, computed_data)
