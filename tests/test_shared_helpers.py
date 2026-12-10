"""Helpers written once in step 10 of the review (04/12/2026), replacing copies: names of the
states (naming.state_name, state_caption), labels and names of the orbitals (naming.
parse_orbital_label, orbital_label, orbital_index, orbital_name), order of the models
(computed_data.reference_first) and index of the emitting state.
"""
from quchemreport.utility_services import naming


def test_state_names_and_captions():
    """naming.state_name / state_caption (step 10 of the review): file names and captions of a
    state, the rank when the symmetries are unknown, "state <n>" without a multiplicity."""
    sym = ["Triplet-A", "Singlet-A", "Triplet-B", "3.002-?Sym"]
    assert [naming.state_name(sym, k) for k in range(4)] == ["T1", "S1", "T2", "4"]
    assert [naming.state_caption(sym, k) for k in range(4)] == ["T1", "S1", "T2", "state 4"]
    assert naming.state_name(None, 2) == "3" and naming.state_caption(None, 2) == "state 3"
    assert naming.state_name(sym, 6) == "7"


def test_orbital_labels_and_names():
    """naming.parse_orbital_label / orbital_label / orbital_index / orbital_name (step 10 of the
    review): one parser of the labels of MO_list and one writer of the orbital names."""
    assert naming.parse_orbital_label("HOMO") == ("homo", 0)
    assert naming.parse_orbital_label("lumo+2") == ("lumo", 2)
    assert naming.parse_orbital_label("homo-1") == ("homo", -1)
    assert naming.parse_orbital_label("homo - 1") is None        # no space, as before in the YAML
    assert naming.parse_orbital_label("sigma") is None
    assert naming.orbital_label("homo", 0) == "homo" and naming.orbital_label("lumo", 2) == "lumo+2"
    assert naming.orbital_label("homo", -1) == "homo-1"
    homo = 7
    assert naming.orbital_index("homo", 0, homo) == 7 and naming.orbital_index("homo", -1, homo) == 6
    assert naming.orbital_index("lumo", 0, homo) == 8 and naming.orbital_index("lumo", 2, homo) == 10
    assert [naming.orbital_name(k, homo) for k in (5, 7, 8, 10)] == ["HOMO-2", "HOMO", "LUMO", "LUMO+2"]
    assert [naming.orbital_name(k, homo, short=True) for k in (6, 7, 8, 9)] == ["H-1", "H", "L", "L+1"]


def test_reference_first():
    """computed_data.reference_first (step 10 of the review; in layout until 10/12/2026): the reference first, the original order
    when it is not one of the models."""
    from quchemreport.utility_services.computed_data import reference_first
    assert reference_first(4, 2) == [2, 0, 1, 3]
    assert reference_first(4, 0) == [0, 1, 2, 3]
    assert reference_first(3, None) == [0, 1, 2] and reference_first(3, 5) == [0, 1, 2]


def test_emitting_state_index():
    """naming.emitting_state_index: excited_state_number (1-based) -> index, None outside [1, n]."""
    assert naming.emitting_state_index(1, 5) == 0 and naming.emitting_state_index(5, 5) == 4
    assert naming.emitting_state_index(6, 5) is None and naming.emitting_state_index(0, 5) is None
    assert naming.emitting_state_index(-1, 5) is None and naming.emitting_state_index(None, 5) is None
    assert naming.emitting_state_index(1, 0) is None


def test_states_summary():
    """naming.states_summary (step 10.5, 05/12/2026): fixed order, a word per multiplicity."""
    assert naming.states_summary(["Triplet-A", "Singlet-A", "Triplet-B", "Singlet-B"]) == "2 singlets, 2 triplets"
    assert naming.states_summary(["Doublet-A"] * 3) == "3 doublets"
    assert naming.states_summary(["Quartet", "Doublet", "3.002-?Sym"]) == "1 doublet, 1 quartet, 1 state"
    assert naming.states_summary([]) == "" and naming.states_summary(None) == ""
