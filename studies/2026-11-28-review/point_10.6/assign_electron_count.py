"""Assignment of point 10.6 (a): the electron count of calc_orb moves to electron_count."""
PACKAGE = "quchemreport.data_enrichment"
KEEP = "calc_orb"
MOVED = {"nuclear_charges", "valence_electrons", "electron_count_error"}

def assign(name, line):
    return "electron_count" if name in MOVED else KEEP

DOCS = {"electron_count": "Electrons described by the orbitals of a model: nuclear charges seen by the valence electrons\n"
                          "(effective core potentials), number of valence electrons, and the check that the occupied\n"
                          "orbitals hold them. Used by calc_orb, electrostatic_potential and qmckl_backend."}
