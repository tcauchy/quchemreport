"""Names shared by data_enrichment, visualization_engine and report_generator: labels of the
excited states and of the orbitals, names of the picture files."""

import re

# Letters of the multiplicities; the states of an open-shell reference are named after it by
# scanlog._unrestricted_states (triplet O2: T1, T2...; a radical: D1, D2...)
SPIN_LETTERS = {"Singlet": "S", "Doublet": "D", "Triplet": "T", "Quartet": "Q", "Quintet": "P"}


def spin_letter(state_symmetry):
    """'S' for a singlet state, 'T' for a triplet (D, Q, P for doublets, quartets, quintets),
    '' otherwise (no multiplicity, e.g. '3.002-?Sym' as cclib reads unrestricted Gaussian states).

    state_symmetry is the symmetry string of ONE state (cclib etsyms element:
    'Singlet-A', 'Triplet-B2', 'Singlet' for ORCA...)."""
    sym = str(state_symmetry)
    for name, letter in SPIN_LETTERS.items():
        if name in sym:
            return letter
    return ""


# Words of the multiplicities in the summaries of the states (states_summary), in this order
SPIN_WORDS = {"S": "singlet", "D": "doublet", "T": "triplet", "Q": "quartet", "P": "quintet"}


def states_summary(state_symmetries):
    """'10 singlets, 10 triplets' from the symmetries of the excited states of a log: singlets,
    doublets, triplets, quartets, quintets, then the states without a multiplicity ('state').

    Why (step 10 of the review, Thomas Cauchy, 05/12/2026): the table of the log files and the
    computational details had each their summary. The first one followed the order of the log
    (HCFClBr ORCA with spin-orbit coupling: "10 triplets, 10 singlets", "10 singlets,
    10 triplets" in the second), the second one wrote "states" for doublets and quartets. One
    summary, in a fixed order, with a word for each multiplicity."""
    if not state_symmetries:
        return ""
    counts = {}
    for sym in state_symmetries:
        word = SPIN_WORDS.get(spin_letter(sym), "state")
        counts[word] = counts.get(word, 0) + 1
    order = list(SPIN_WORDS.values()) + ["state"]
    return ", ".join(f"{counts[word]} {word}{'s' if counts[word] > 1 else ''}"
                     for word in order if word in counts)


def state_number(state_symmetries, k):
    """Number of the state k (0-based, in the order of the log, i.e. of the energies) within
    its multiplicity: the n of S<n> / T<n>. A TD with singlets and triplets (ORCA: triplets
    true; Gaussian: 50-50) gives T1, S1, T2... instead of the global rank (T1, S2, T3...).
    States without a multiplicity (unrestricted calculations) keep their global number k + 1."""
    letter = spin_letter(state_symmetries[k])
    if not letter:
        return k + 1
    return sum(1 for sym in state_symmetries[:k + 1] if spin_letter(sym) == letter)


def state_label(state_symmetries, k):
    """'S1', 'T2'... of the state k (see state_number); '3' for a state without a multiplicity."""
    return f"{spin_letter(state_symmetries[k])}{state_number(state_symmetries, k)}"


def state_name(state_symmetries, k):
    """Name of the state k in the picture names: state_label ('S1', or '3' for a state without
    a multiplicity), or the rank k + 1 when the symmetries are unknown (None, or shorter
    than k + 1)."""
    if state_symmetries is None or k >= len(state_symmetries):
        return str(k + 1)
    return state_label(state_symmetries, k)


def state_caption(state_symmetries, k):
    """Name of the state k in the captions of the report: 'S1', 'T2'... or 'state 3' for a
    state without a multiplicity (state_name). Why one function (step 10 of the review,
    04/12/2026): spin_letter + state_number + "state {number}" were written by hand in four
    places of the report."""
    name = state_name(state_symmetries, k)
    return name if name[0].isalpha() else f"state {name}"


def emitting_state_index(excited_state_number, n_states):
    """0-based index of the state given by excited_state_number (1-based, among all the states of
    the log, as in the YAML file), None when it is missing or not in [1, n_states]. Why one
    function (step 10 of the review, 04/12/2026): the conversion and its check were written in
    eight places of data_enrichment, visualization_engine and report_generator, in three forms."""
    if excited_state_number is None or not 0 < excited_state_number <= n_states:
        return None
    return excited_state_number - 1


def state_labels(state_symmetries):
    """Labels (S1, T1, S2...) of all the states (see state_label)."""
    return [state_label(state_symmetries, k) for k in range(len(state_symmetries))]



# Orbitals. Why one place (step 10 of the review, 04/12/2026): the labels of MO_analysis.MO_list
# were parsed twice with two regular expressions (data_enrichment.wavefunction and orbitals_on_grid, which
# also accepted spaces), and the names HOMO-1 / H-1 of the report were written by two functions.
# Labels: lower case, as in the YAML file and the picture names ('homo', 'lumo+2'); names: upper
# case in the report ('HOMO-1'), short in the main excitations ('H-1').
ORBITAL_LABEL = re.compile(r"(homo|lumo)([+-]?\d*)")


def parse_orbital_label(label):
    """('homo' or 'lumo', offset) of a label of MO_list ('HOMO', 'lumo+2', 'homo-1'; case
    ignored, no space), None when it is not one."""
    m = ORBITAL_LABEL.fullmatch(str(label).lower())
    return (m.group(1), int(m.group(2) or 0)) if m else None


def orbital_label(acronym, offset):
    """Label of an orbital from its acronym and offset: ('homo', 0) -> 'homo', ('lumo', 2) -> 'lumo+2'."""
    if offset == 0:
        return acronym
    return f"{acronym}{f'+{offset}' if offset > 0 else offset}"


def orbital_index(acronym, offset, homo):
    """0-based index of an orbital: homo + offset, one more for a LUMO (lumo+n is homo + n + 1)."""
    return homo + offset + (1 if acronym == "lumo" else 0)


def orbital_name(index, homo, short=False):
    """'HOMO', 'HOMO-1', 'LUMO', 'LUMO+2'... of the 0-based orbital index (homo: 0-based HOMO);
    'H', 'H-1', 'L', 'L+2'... when short."""
    occupied, virtual = ("H", "L") if short else ("HOMO", "LUMO")
    if index <= homo:
        return occupied if index == homo else f"{occupied}-{homo - index}"
    return virtual if index == homo + 1 else f"{virtual}+{index - homo - 1}"

# Names of the picture files of the output folder, written by visualization_engine and read by
# report_generator. Why one function per kind of picture (step 9 of the review, 04/12/2026): each
# name was built twice, as a prefix in generate_visualization completed by a suffix in the viz_*
# and spectrum_plots functions, and as a whole f-string in the report (22 places); a difference of one
# character left the picture out of the report without a message (the report shows the files it
# finds, os.path.isfile). log_idx is the index of the model (0-based); the names carry log_idx + 1.
# Every name matches execution_engine.output_folder.OWN_FILES (the files deleted by
# output.if_exists: overwrite), tests/test_picture_names.py.

def log_prefix(log_idx, emission=False):
    """'img-log<k>' of the pictures of a model, 'img-log<k>-emi' for those of its emitting state."""
    return f"img-log{log_idx + 1}" + ("-emi" if emission else "")


def second_view(name):
    """Name of the second point of view of a picture: '_cam2' before '.png'."""
    if not name.endswith(".png"):
        raise ValueError(f"not a picture name: {name}")
    return name[:-len(".png")] + "_cam2.png"


def topology_picture(log_idx):
    """Molecule with the atom numbers."""
    return f"{log_prefix(log_idx)}-TOPOLOGY.png"


def ground_state_dipole_picture(log_idx):
    """Ground-state dipole moment (output.include.molecule.ground_state_dipole)."""
    return f"{log_prefix(log_idx)}-GSDIP.png"


def mo_picture(log_idx, label):
    """Molecular orbital; label as in MO_labels ('HOMO', 'LUMO+1', 'HOMO_alpha'...)."""
    return f"{log_prefix(log_idx)}-MO-{label}.png"


def mep_picture(log_idx):
    """Molecular electrostatic potential on the density isosurface."""
    return f"{log_prefix(log_idx)}-MEP.png"


def mep_colorbar_picture(log_idx):
    """Colour bar of the MEP picture."""
    return f"{log_prefix(log_idx)}-MEP_colorbar.png"


def fukui_picture(kind):
    """Fukui function of the reference; kind 'f_plus' or 'f_minus' (img-fukui-SP_plus.png and
    img-fukui-SP_minus.png until 07/12/2026: they are the Fukui functions, not the single points)."""
    return f"img-fukui-{kind}.png"


def dual_descriptor_picture():
    """Dual descriptor f+ - f- of the reference (img-Fdual.png until 07/12/2026)."""
    return "img-dual_descriptor.png"


def edd_picture(log_idx, state, emission=False):
    """Electron density difference of a state; state 'S1', 'T2' or the number alone ('3') for a
    state without multiplicity."""
    return f"{log_prefix(log_idx, emission)}-EDD-{state}.png"


def transition_density_picture(log_idx, state, emission=False):
    """Transition density of a state (state as in edd_picture)."""
    return f"{log_prefix(log_idx, emission)}-TDEN-{state}.png"


def transition_dipole_picture(log_idx, state, emission=False):
    """Transition dipoles (arrows) of a state (state as in edd_picture)."""
    return f"{log_prefix(log_idx, emission)}-TDIP-{state}.png"




def nto_prefix(log_idx, state, pair):
    """Prefix of the pictures of an NTO pair (pair numbered from 1); the hole and the electron are
    drawn by viz_MO, which adds '-MO-hole' and '-MO-electron' (nto_picture)."""
    return f"{log_prefix(log_idx)}-NTO-{state}-pair{pair}"


def nto_picture(log_idx, state, pair, part):
    """Hole (part 'hole') or electron (part 'electron') of an NTO pair."""
    return f"{nto_prefix(log_idx, state, pair)}-MO-{part}.png"


def absorption_spectrum_picture(log_idx):
    """UV-visible absorption spectrum."""
    return f"{log_prefix(log_idx)}-UV-Abso-Spectrum.png"


def cd_spectrum_picture(log_idx):
    """Circular dichroism spectrum."""
    return f"{log_prefix(log_idx)}-UV-CD-Spectrum.png"


def emission_spectrum_picture(log_idx):
    """Emission spectrum of an optimized excited state."""
    return f"{log_prefix(log_idx)}-UV-Emi-Spectrum.png"


def cpl_spectrum_picture(log_idx):
    """Circularly polarized luminescence spectrum of an optimized excited state."""
    return f"{log_prefix(log_idx)}-UV-CD-Emi-Spectrum.png"


def phosphorescence_spectrum_picture(log_idx):
    """Phosphorescence spectrum of an optimized triplet (spin-orbit coupling)."""
    return f"{log_prefix(log_idx)}-Phospho-Spectrum.png"


def jablonski_picture(log_idx):
    """Jablonski-Perrin diagram of a calculation with spin-orbit coupling."""
    return f"{log_prefix(log_idx)}-Jablonski.png"
