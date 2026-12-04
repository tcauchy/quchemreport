"""Names shared by visualization_engine and report_generator: labels of the excited states and
names of the picture files."""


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


def state_labels(state_symmetries):
    """Labels (S1, T1, S2...) of all the states (see state_label)."""
    return [state_label(state_symmetries, k) for k in range(len(state_symmetries))]


# Names of the picture files of the output folder, written by visualization_engine and read by
# report_generator. Why one function per kind of picture (step 9 of the review, 04/12/2026): each
# name was built twice, as a prefix in generate_visualization completed by a suffix in the viz_*
# and visu_plots functions, and as a whole f-string in the report (22 places); a difference of one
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
    """Fukui function of the reference; kind 'SP_plus' (f+) or 'SP_minus' (f-)."""
    return f"img-fukui-{kind}.png"


def dual_descriptor_picture():
    """Dual descriptor f+ - f- of the reference."""
    return "img-Fdual.png"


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


def dipole_picture(log_idx, state, emission=False):
    """Dipole arrows of a state (visualization_engine.excited_states.viz_dip; state as in
    edd_picture). Not shown in the report (found on 04/12/2026, step 9 of the review)."""
    return f"{log_prefix(log_idx, emission)}-DIP-{state}.png"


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
