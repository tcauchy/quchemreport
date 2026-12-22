"""Report section: vertical excited states (transitions table, absorption and CD spectra, density
differences, transition densities, NTO, spin-orbit couplings).

Moved from generate_report.py, unchanged (step 6 of the review, 04/12/2026).
"""

from collections.abc import Sequence
import numpy as np
from pylatex import Document, Section, MultiColumn,Tabular, LongTable
from pylatex.base_classes import Container
from pylatex.utils import italic, bold, NoEscape, escape_latex
from quchemreport.utility_services.picture_manifest import PictureManifest
from quchemreport.utility_services.parameters import ZERO_FIELD, PRINT_EVERY_AMPLITUDE
from quchemreport.config.config import OutputInclude
from quchemreport.utility_services.computed_data import ComputedData, PrintingLimits
from quchemreport.data_enrichment.chiroptics import FULL_LINEAR_RESPONSE_METHODS
from quchemreport.data_enrichment.spin_contamination import S2_CONTAMINATION
from quchemreport.utility_services.parameters import GAUGE_DISAGREEMENT_THRESHOLD
from quchemreport.utility_services.settings import SurfaceColors
from quchemreport.utility_services.units import (NM_PER_CM, CM1_PER_EV)
from quchemreport.utility_services.naming import (absorption_spectrum_picture, cd_spectrum_picture,
                                                  cpl_spectrum_picture,
                                                  edd_picture, jablonski_picture, nto_picture,
                                                  orbital_name, second_view, state_caption,
                                                  state_label, state_name, state_number,
                                                  transition_density_picture,
                                                  transition_dipole_picture)
from quchemreport.report_generator.layout import (
    CENTERED,
    RAGGED,
    color_of,
    figure_grid,
    isovalue_label,
    isovalue_rule_text,
    zero_field_pictures,
    figure_one_col,
    fmt_signed)


# Smallest weight (%, C^2 x 100, truncated) of an excitation in the "Main excitations" column: 5 for the
# vertical states, 1 for the optimized (emitting) states. Why 1 (Thomas Cauchy, 14/12/2026): the emitting states
# showed every printed excitation (threshold 0, code of 2025, no reason recorded), harmless with the default
# printing (Gaussian |c| > 0.1, ORCA weight > 0.01: every printed weight is at least 1 %) but hundreds of "(0)"
# entries once every amplitude is printed (IOp(9/40=4), tprint 1e-8; 2402 in the report of camphor). 1 keeps the
# reports of logs printed by default unchanged; 5 as for absorption was not chosen, since it would drop the
# excitations of 1 to 5 % from the emission tables made so far.
MAIN_EXCITATION_MIN_WEIGHT = 5
EMITTING_MAIN_EXCITATION_MIN_WEIGHT = 1


def build_CIS_string(transitions, homo_ind, filter_threshold=MAIN_EXCITATION_MIN_WEIGHT):
    """Main excitations of a state as LaTeX, e.g. ``H$\to$L (95)``: orbitals named from the
    HOMO (H) and LUMO (L) of their spin, alpha/beta for unrestricted calculations, and weight
    in % (C^2 x 100), for the weights of at least filter_threshold %.

    The orbital numbers (16->17) of the former tables had to be compared with the HOMO
    number of the wavefunction section; the orbital number is kept in the table caption.

    "N/A" when the log gives no coefficient (NaN): ORCA without TDA prints the weights of the
    excitations only, which cclib does not keep; int(NaN) stopped the report until 04/12/2026
    (review finding 1.3, tests/data/orca6/h2co/TD_noTDA).
    """
    if transitions and all(np.isnan(ST[2]) for ST in transitions):
        return "N/A"
    parts = []
    unrestricted = len(homo_ind) == 2
    for ST in transitions:
        if np.isnan(ST[2]):
            continue
        coeff = int(ST[2] ** 2 * 100)
        if coeff >= filter_threshold:
            mo_i, spin_i = ST[0]
            mo_f, spin_f = ST[1]
            spin = {0: r"$\alpha$", 1: r"$\beta$"} if unrestricted else {0: "", 1: ""}
            homo_i = homo_ind[spin_i] if unrestricted else homo_ind[0]
            homo_f = homo_ind[spin_f] if unrestricted else homo_ind[0]
            parts.append(f"{orbital_name(mo_i, homo_i, short=True)}{spin.get(spin_i, '')}$\\to$"
                         f"{orbital_name(mo_f, homo_f, short=True)}{spin.get(spin_f, '')} ({coeff})")
    return NoEscape(", ".join(parts))


MULTIPLICITY_WORDS = {2: "doublet", 3: "triplet", 4: "quartet", 5: "quintet"}


_GREEK = {"sigma": r"\Sigma", "pi": r"\Pi", "delta": r"\Delta", "phi": r"\Phi"}


def fmt_spatial_symmetry(sym):
    """Spatial symmetry of a state for LaTeX: 'sigma.u' (cclib, linear molecules) -> Sigma_u,
    other labels (A1, B2...) unchanged."""
    if "." in sym:
        name, rest = sym.split(".", 1)
        if name.lower() in _GREEK:
            return NoEscape(f"${_GREEK[name.lower()]}_{{{escape_latex(rest)}}}$")
    return escape_latex(sym)


def velocity_rotatory_strengths(computed_data: ComputedData, log_idx):
    """Rotatory strengths in the velocity gauge of a log, computed by
    data_enrichment.excited_states.compute_velocity_rotatory_strengths, or None (no velocity or
    magnetic transition dipoles, e.g. ORCA without our cclib change)."""
    return computed_data.derived.excited_states.rotatory_strengths_velocity[log_idx]


def chiroptical_note(computed_data, log_idx, spectrum, source):
    """Sentence replacing a CD or CPL spectrum that is not drawn (chiroptics.compute_chirality):
    achiral geometry, or chiral geometry with a flat spectrum; "" when it is drawn or when the log
    has no rotatory strengths."""
    from quchemreport.utility_services.parameters import CHIRAL_MIRROR_RMSD, CHIRAL_ROTATORY_STRENGTH
    excited = computed_data.derived.excited_states
    distance = excited.mirror_distance[log_idx]
    largest = excited.largest_rotatory_strength[log_idx]
    if distance is None or largest is None or excited.chiroptical[log_idx]:
        return ""
    if distance <= CHIRAL_MIRROR_RMSD:
        noise = (f"; its rotatory strengths, up to {largest:.2g} (1e-40 erg.esu.cm/G), are numerical noise"
                 if largest > CHIRAL_ROTATORY_STRENGTH else "")
        return (f"No {spectrum} spectrum: the geometry of {source} is superimposable on its mirror image "
                f"(within {100 * distance:.2g} pm once superimposed, below {100 * CHIRAL_MIRROR_RMSD:g} pm), so the molecule is "
                f"achiral in this geometry{noise}.\n")
    return (f"No {spectrum} spectrum: the geometry of {source} is chiral, but every rotatory strength is below "
            f"{CHIRAL_ROTATORY_STRENGTH:g} (1e-40 erg.esu.cm/G; largest {largest:.1e}): the spectrum would be flat. "
            "The rotatory strengths are in the table of the states.\n")


def dark_states_note(heights):
    """Caption sentence for the open circles of the spectra (spectrum_plots.DARK_MARKER), or "" when
    no stick is below spectrum_plots.VISIBLE_SHARE of the largest one."""
    from quchemreport.visualization_engine.spectrum_plots import VISIBLE_SHARE
    values = [abs(h) for h in (heights or []) if h is not None]
    if not values or not any(v <= VISIBLE_SHARE * max(values) for v in values):
        return ""
    return (f" Open circles: states too weak to be seen (below {100 * VISIBLE_SHARE:g} % of the largest stick); "
            "the axis reaches the lowest computed state, even a dark one.")


# Sources of the band shapes of the spectra (data_enrichment.spectra), cited in their captions with
# their DOI (Thomas Cauchy, 08/12/2026: the references of the report carry their DOI)
ABSORPTION_BANDS_SOURCE = (" Band heights from the oscillator strengths as in the Gaussian, Inc. technical note "
                           "\"Creating UV/Visible Plots from the Results of Excited States Calculations\" "
                           "(gaussian.com/uvvisplot).")
CD_BANDS_SOURCE = (" Band heights from the rotatory strengths: Stephens and Harada, Chirality 2010, 22, 229, "
                   "doi:10.1002/chir.20733.")
# Gauge of the rotatory strengths of the CD and CPL spectra, named in their captions with the reason of the
# choice (audit finding F-SCI-3: the captions did not say it until 14/12/2026, while the table gives both gauges
# and the two can differ, even in sign, with TDA; gauge chosen from the method since 15/12/2026,
# chiroptics.spectrum_rotatory_strengths; studies/2026-12-06-audits/point_fsci3/FINDINGS.md).
CD_GAUGE_LENGTH = (" Rotatory strengths in the length gauge, R(length), which depends on the origin of the "
                   "program.")
CD_GAUGE_VELOCITY = (" Rotatory strengths in the velocity gauge, R(velocity), which does not depend on the "
                     "origin.")
# Tamm-Dancoff method -> the full linear response its R(velocity) is compared with
TAMM_DANCOFF_REFERENCE = {"TDA": "full TD-DFT", "CIS": "full TD-HF"}


def cd_gauge_sentence(computed_data: ComputedData, log_idx: int) -> str:
    """Caption sentence of the gauge of the CD or CPL spectrum of a log, with the reason when it is the length
    gauge for a reason the reader cannot guess (chiroptics.spectrum_rotatory_strengths)."""
    if computed_data.derived.excited_states.spectrum_gauge[log_idx] == "velocity":
        return CD_GAUGE_VELOCITY
    method = computed_data.comp_details.excited_states.method[log_idx]
    if method in TAMM_DANCOFF_REFERENCE:
        return (CD_GAUGE_LENGTH[:-1] + f": with the Tamm-Dancoff approximation ({method}), R(velocity) is farther "
                f"from {TAMM_DANCOFF_REFERENCE[method]}.")
    if method in FULL_LINEAR_RESPONSE_METHODS:
        return CD_GAUGE_LENGTH[:-1] + "; the log gives no velocity transition dipoles."
    return CD_GAUGE_LENGTH


OTHER_GAUGE = {"velocity": "length", "length": "velocity"}


def cd_disagreement_sentence(computed_data: ComputedData, log_idx: int) -> str:
    """Caption sentence of the dashed curve of a CD spectrum whose two gauges disagree (CD_gauges_disagree;
    audit finding F-SCI-3, 15/12/2026), "" otherwise."""
    es = computed_data.derived.excited_states
    fraction = es.gauge_disagreement[log_idx]
    if not es.CD_gauges_disagree[log_idx]:
        return ""
    return (f" Dashed: the curve from R({OTHER_GAUGE[es.spectrum_gauge[log_idx]]}); the two gauges give opposite "
            f"signs for a band of {100 * fraction:.0f} % of the largest, at {NM_PER_CM / es.gauge_disagreement_cm[log_idx]:.0f} "
            f"nm (threshold {100 * GAUGE_DISAGREEMENT_THRESHOLD:.0f} %): the sign of such bands is uncertain.")


def cpl_disagreement_sentence(computed_data: ComputedData, log_idx: int) -> str:
    """Caption sentence of the dashed curve of a CPL spectrum whose emitting state has opposite rotatory strengths
    in the two gauges (CPL_gauges_disagree; F-SCI-3, 15/12/2026), "" otherwise."""
    opt = computed_data.derived.optimized_excited_states
    if not opt.CPL_gauges_disagree[log_idx]:
        return ""
    gauge = computed_data.derived.excited_states.spectrum_gauge[log_idx]
    main, other = opt.CPL_rotatory_strengths[log_idx]
    return (f" Dashed: the curve from R({OTHER_GAUGE[gauge]}); the rotatory strength of the emitting state has "
            f"opposite signs in the two gauges (R({gauge}) {main:+.2f}, R({OTHER_GAUGE[gauge]}) {other:+.2f}): "
            "the sign of the CPL is uncertain.")


def tda_chiroptics_logs(computed_data: ComputedData, pictures: PictureManifest) -> list:
    """(log index, file, CD drawn) of the Tamm-Dancoff logs (method TDA or CIS) whose CD or CPL spectrum is drawn,
    for tda_chiroptics_note."""
    out = []
    for i, name in enumerate(computed_data.metadata.log_files):
        if computed_data.comp_details.excited_states.method[i] not in TAMM_DANCOFF_REFERENCE:
            continue
        cd = pictures.drawn(cd_spectrum_picture(i))
        if cd or pictures.drawn(cpl_spectrum_picture(i)):
            out.append((i, name, cd))
    return out


def tda_chiroptics_note(logs) -> NoEscape | None:
    """Paragraph, once per report, for the Tamm-Dancoff logs with a CD or CPL spectrum (tda_chiroptics_logs): why
    their gauges stay ambiguous and how to remove it, with what ORCA's full TD-DFT costs; None without such logs.

    Why (audit finding F-SCI-3; Thomas Cauchy, 14-15/12/2026: then say that tda false, on the other hand, does
    not allow the EDD to be computed): measured (studies/2026-12-06-audits/point_fsci3/FINDINGS.md), in full TD-DFT
    R(length) and R(velocity) converge to each other with the basis (within 3 % from def2-TZVP, HCFClBr and
    camphor), in TDA they never do, so a full TD-DFT calculation removes the ambiguity of the dashed curves. It is
    not said that full TD-DFT is closer to experiment: not established. ORCA 6.1 and 7.0 with tda false print the
    weights of the excitations only, not their signed amplitudes (review finding 1.3; point_fsci3/FINDINGS.md,
    "ORCA 7.0 with tda false"; docs/manual/manual.md, "ORCA: keep the Tamm-Dancoff approximation"). One report
    with both logs works: studies/2026-12-06-audits/point_fsci3/two_td (job 63343)."""
    if not logs:
        return None
    files = ", ".join(name for _, name, _ in logs)
    return NoEscape(escape_latex(
        f"The excited states of {files} were computed with the Tamm-Dancoff approximation, in which the length and "
        "velocity rotatory strengths do not converge to each other with the basis set; in full TD-DFT they do. "
        "For CD and CPL, a full TD-DFT calculation removes this ambiguity (Gaussian: the default; ORCA: tda false "
        "in the %tddft block). With ORCA, tda false prints only the weights of the excitations: that log gives the "
        "energies, strengths and spectra, but no density difference, transition density, NTO, ")
        + r"$\Lambda$, d$_{CT}$ or q$_{CT}$" + escape_latex("; keep the TDA log for them.") + "\n")


def fwhm_text(computed_data: ComputedData):
    """FWHM of the spectra for the captions, e.g. '3000 cm-1' (output.spectrum_fwhm)."""
    from quchemreport.utility_services.parameters import SPECTRUM_FWHM
    return f"{(computed_data.metadata.spectrum_fwhm or SPECTRUM_FWHM):g} cm-1"


def selection_note(computed_data: ComputedData, log_idx):
    """Sentence of the transitions table giving why each state was selected (selection.mode
    relevant, data_enrichment.excited_states.select_excited_states_indices), states with the
    same reasons together, and the states left out by the cap; "" for the other modes."""
    reasons = computed_data.derived.excited_states.selection_reasons[log_idx]
    if not reasons:
        return ""
    energies = computed_data.results.excited_states.et_energies[log_idx]
    et_sym = computed_data.results.excited_states.et_sym[log_idx]
    groups = {}
    for k in sorted(reasons, key=lambda k: energies[k]):
        groups.setdefault(", ".join(reasons[k]), []).append(state_label(et_sym, k))
    text = (f" States shown ({len(reasons)} of {len(energies)}): "
            + "; ".join(f"{', '.join(labels)}: {why}" for why, labels in groups.items()) + ".")
    dropped = computed_data.derived.excited_states.selection_dropped[log_idx]
    if dropped:
        text += (" Also relevant but left out by the cap (selection.max_selected_states): "
                 + ", ".join(state_label(et_sym, k) for k in sorted(dropped, key=lambda k: energies[k])) + ".")
    return " " + escape_latex(text.strip())


def _ct_unavailable_reasons(computed_data: ComputedData, log_idx: int, section: str) -> list:
    """Reasons, in their order and without repeats, of the unavailable marks of a section for one log
    (data_enrichment.section_status.mark): why the charge-transfer indices of its table are missing.

    Why (Codex review of 5ac4272..b190566, finding F3d, 22/12/2026): the note said "no excitation amplitudes in the log,
    or no MO coefficients (pop=full gfprint for Gaussian)" for every log, an ORCA one or one with its orbitals at another
    geometry included, while the status table gave the true reason; the note now gives the same one, with the keywords of
    the program of the log (data_enrichment.excited_states._td_orbitals)."""
    log_file = computed_data.metadata.log_files[log_idx]
    reasons = []
    for s in computed_data.derived.section_status or []:
        if (s.section == section and s.status == "unavailable" and s.log_file == log_file and s.reason
                and s.reason not in reasons):
            reasons.append(s.reason)
    return reasons


def render_excited_state_transitions_table(doc, computed_data: ComputedData, log_idx, is_optimized=False, indices=None, layout="full", title=""):

    """Table of the selected excited states of a model: symmetry, wavelength (nm) and
    wavenumber (cm-1), oscillator and rotatory strengths, main excitations in %
    (build_CIS_string), and charge-transfer indices in full reports.


    Returns
    -------
    bool
        Whether something was added to the section.
    """
    log_files = computed_data.metadata.log_files[log_idx]
    homo_ind = computed_data.results.wavefunction.homo_indexes[log_idx]
    et_energies = computed_data.results.excited_states.et_energies[log_idx]
    et_oscs = computed_data.results.excited_states.et_oscs[log_idx]
    et_rot = computed_data.results.excited_states.et_rot[log_idx]
    et_transitions = computed_data.results.excited_states.et_transitions[log_idx]
    et_sym = computed_data.results.excited_states.et_sym[log_idx]

    # Skip is data is missing for excited state
    if (
        homo_ind == None
        or et_energies == None
        or et_oscs == None
        or et_transitions == None
        or et_sym == None
    ):
        return False
    # Rotatory strengths are optional (not printed by every program/version): no R column then.
    has_rot = et_rot is not None and len(et_rot) == len(et_energies)
    # R(velocity), computed from the velocity and magnetic transition dipoles (Gaussian)
    r_vel = velocity_rotatory_strengths(computed_data, log_idx) if has_rot else None
    has_vel = r_vel is not None
    
    if is_optimized:
        Tozer_lambda = computed_data.derived.optimized_excited_states.Tozer_lambda[log_idx]
        d_ct = computed_data.derived.optimized_excited_states.d_ct[log_idx]
        q_ct = computed_data.derived.optimized_excited_states.q_ct[log_idx]
    else:
        Tozer_lambda = computed_data.derived.excited_states.Tozer_lambda[log_idx]
        d_ct = computed_data.derived.excited_states.d_ct[log_idx]
        q_ct = computed_data.derived.excited_states.q_ct[log_idx]
    
    if is_optimized:
        regime = computed_data.comp_details.excited_states.solvation[log_idx]
        title = ("Table. Excited state at its optimized geometry (vertical emission"
                 + (f", solvent in {regime}" if regime else "") + ").")
    else:
        title = "Table. Vertical excitations from the ground state."
        specific = computed_data.comp_details.excited_states.state_specific[log_idx]
        if specific and specific["method"] == "external iteration":
            title = ("Table. Excitations in the solvent polarized by one state (last cycle of an external iteration): not the "
                     "absorption of the molecule.")

    et_nm = [NM_PER_CM / e if e else 0 for e in et_energies]

    if indices is None:
        indices = range(len(et_transitions))
    indices = list(indices)

    # Charge-transfer indices of each state, None when not computed: no orbitals of the TD log or orbitals at another
    # geometry (data_enrichment.excited_states._td_orbitals: no list at all), not enough memory, no excitation
    # amplitudes for the state, or only their weights (ORCA without TDA); the note gives the reasons recorded for this
    # log (_ct_unavailable_reasons). Until 04/12/2026 the table was left out when the lists were missing, and the
    # rows of the states without indices were skipped, leaving a table without rows, although
    # the wavelength, f and R are read (review finding 1.3). Now every state of indices (the
    # selected states, given by render_ES_transitions in full and si reports) has its row;
    # the columns are shown when at least one state has the indices, "N/A" for the others
    # (Thomas Cauchy, 04/12/2026). Text reports have no such columns.
    def ct_values(idx):
        if Tozer_lambda is None or d_ct is None or q_ct is None:
            return None
        values = (Tozer_lambda[idx], d_ct[idx], q_ct[idx])
        return None if any(v is None for v in values) else values
    has_ct = any(ct_values(idx) is not None for idx in indices)
    no_ct = any(ct_values(idx) is None for idx in indices)
    no_coefficients = any(et_transitions[idx] and all(np.isnan(t[2]) for t in et_transitions[idx])
                          for idx in indices)
    # Spatial symmetry only (A, B2...): the spin is in the S/T label; ORCA gives none, and
    # the column is then left out
    spatial = [str(sym).split("-", 1)[1] if "-" in str(sym) else "" for sym in et_sym]
    has_sym = any(spatial[idx] for idx in indices)
    # Rank of the state in the log (the excited_state_number of the YAML file) when it differs
    # from the number within the multiplicity (TD with singlets and triplets): own column
    # instead of the former "S1 (2)" next to a plain "T1"
    mixed = any(state_number(et_sym, idx) != idx + 1 for idx in indices)

    doc.append(NoEscape(r'\begin{center}'))
    
    # <S^2> of the states of an open-shell reference (scanlog._unrestricted_states)
    et_s2 = computed_data.results.excited_states.et_s2[log_idx]
    has_s2 = et_s2 is not None and len(et_s2) == len(et_energies)
    if has_s2:
        mult = computed_data.molecule.multiplicity[log_idx] or 1
        s2_pure = (mult - 1) / 2 * ((mult - 1) / 2 + 1)
    header = (["No."] if mixed else []) + ["State"] + (["Sym."] if has_sym else []) \
        + ["nm", NoEscape(r"cm$^{-1}$"), italic("f")] + (["R (len.)", "R (vel.)"] if has_vel else ["R"] if has_rot else []) \
        + ([NoEscape(r"$\langle S^2\rangle$")] if has_s2 else [])
    if has_ct:
        header += [NoEscape(r"$\Lambda$"), NoEscape(r"d$_{CT}$ (pm)"), NoEscape(r"q$_{CT}$ (e)")]
    header += [NoEscape(r"Main excitations (\%)")]
    ncols = len(header)

    # Width (16/12/2026): R(velocity), <S^2> and the charge-transfer indices made the tables of 11 and 12 columns 19 to
    # 58 pt wider than the text. 4 pt instead of 6 pt between the columns (as render_energies, local to the center
    # environment) gives 4 pt per column back, and "Main excitations", the only column that wraps, 1 cm per column
    # beyond 11.
    if ncols >= 10:
        doc.append(NoEscape(r'\setlength{\tabcolsep}{4pt}'))
    table_format = 'r' + 'c' * (ncols - 2) + CENTERED + f'{{{5.5 - max(0, ncols - 11):.1f}cm}}'
    with doc.create(Tabular(table_format)) as es_transitions_table:
        es_transitions_table.add_row([MultiColumn(ncols, align='c', data=title)])
        es_transitions_table.add_row([MultiColumn(ncols, align='c', data=f"Source: {log_files}")])
        es_transitions_table.add_hline()
        es_transitions_table.add_row(header)
        es_transitions_table.add_hline()

        for idx in indices:
            
            energy = et_energies[idx] if et_energies[idx] is not None else 0.0
            nm_val = et_nm[idx] if et_nm[idx] is not None else 0
            osc = et_oscs[idx]
            if has_rot:
                # 2 decimals (27/11/2026, Thomas Cauchy), as R(velocity), computed from the printed
                # vectors to about 0.03 (4 decimals before: Gaussian printed 0.0 and -0.0001, ORCA 0.02572)
                rot_val = fmt_signed(et_rot[idx], 2) if et_rot[idx] is not None else "N/A"

            trans = et_transitions[idx]
            CIS = build_CIS_string(trans, homo_ind, filter_threshold=EMITTING_MAIN_EXCITATION_MIN_WEIGHT
                                   if is_optimized else MAIN_EXCITATION_MIN_WEIGHT)

            # S<n>/T<n> within the multiplicity (as the images)
            row = ([f"{idx + 1}"] if mixed else []) + [state_label(et_sym, idx)] \
                + ([fmt_spatial_symmetry(spatial[idx])] if has_sym else []) + [
                f"{int(nm_val)}",
                f"{int(energy)}",
                f"{osc:.3f}",
            ]
            if has_rot:
                row.append(f"{rot_val}")
            if has_vel:
                # 2 decimals, as R(length): computed from the printed vectors (4 decimals), up to 0.034 off (HCFClBr)
                row.append(fmt_signed(r_vel[idx], 2) if r_vel[idx] is not None else "N/A")
            if has_s2:
                s2 = f"{et_s2[idx]:.3f}"
                row.append(bold(s2) if abs(et_s2[idx] - s2_pure) > S2_CONTAMINATION else s2)

            if has_ct:
                ct = ct_values(idx)
                row += [f"{v:.2f}" for v in ct] if ct is not None else ["N/A"] * 3

            row.append(CIS)
            es_transitions_table.add_row(row)

        es_transitions_table.add_hline()
        homo = homo_ind[0] + 1 if len(homo_ind) == 1 else f"{homo_ind[0] + 1}/{homo_ind[1] + 1}"
        note = (f"H: HOMO (orbital {homo}"
                + (r" for $\alpha$/$\beta$" if len(homo_ind) == 2 else "") + "), L: LUMO. ")
        if mixed:
            note += "No.: rank of the state in the log file. "
        if has_vel:
            note += (r"\textit{f}: oscillator strength; R: rotatory strength ($10^{-40}$ erg.esu.cm/G) in the length "
                     r"and velocity gauges (velocity: computed from the printed velocity and magnetic transition "
                     r"dipoles, within 0.04); R(length) depends on the origin of the program, R(velocity) does not. ")
        elif has_rot:
            note += r"\textit{f}: oscillator strength; R: rotatory strength. "
        if has_s2:
            note += (r"$\langle S^2\rangle$: " + f"{s2_pure:.2f} for a pure {MULTIPLICITY_WORDS.get(mult, 'spin')} state; "
                     f"in bold, more than {S2_CONTAMINATION} away (spin contamination). ")
        if has_ct:
            note += (r"$\Lambda$: hole-electron overlap (0 to 1, small for charge transfer; Peach et al., "
                     r"J. Chem. Phys. 2008, 128, 044118, doi:10.1063/1.2831900); "
                     r"d$_{CT}$, q$_{CT}$: charge-transfer distance and charge (Le Bahers et al., J. Chem. Theory "
                     r"Comput. 2011, 7, 2498, doi:10.1021/ct200308m), from the unrelaxed density difference "
                     r"(Furche and Ahlrichs, J. Chem. Phys. 2002, 117, 7433, doi:10.1063/1.1508368); beyond "
                     r"about 400-500 pm the relaxed density can give a markedly different d$_{CT}$ (Maschietto "
                     r"et al., J. Comput. Chem. 2018, 39, 735, doi:10.1002/jcc.25144).")
        if no_coefficients:
            note += (" N/A: the log gives the weights of the excitations without their coefficients "
                     "(ORCA without TDA), which are not read: no main excitations, "
                     + r"$\Lambda$, d$_{CT}$, q$_{CT}$ or "
                     + "density difference.")
        elif no_ct:
            reasons = _ct_unavailable_reasons(computed_data, log_idx, "emission" if is_optimized else "excited_states")
            note += (r" $\Lambda$, d$_{CT}$, q$_{CT}$ " + ("(N/A) " if has_ct else "") + "not computed"
                     + (": " + escape_latex("; ".join(reasons)) if reasons else "") + ".")
        if not is_optimized:
            note += selection_note(computed_data, log_idx)
        es_transitions_table.add_row([MultiColumn(ncols, align=NoEscape(RAGGED + '{0.95\\textwidth}'),
                                                  data=NoEscape(r"\footnotesize " + note))])

    doc.append(NoEscape(r'\end{center}'))
    
    return True


def render_ES_transitions(section, computed_data: ComputedData, layout):

    """Transition tables of every TD model.

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    log_files = computed_data.metadata.log_files
    job_types = computed_data.comp_details.general.job_type
    isContentAdded = False
    
    for i, _ in enumerate(log_files):
        if job_types[i] == None or  "td" not in job_types[i]:
            continue
        
        # the selected states (data_enrichment.excited_states.select_excited_states_indices; the
        # text verbosity, removed on 10/12/2026, showed every state). Until 04/12/2026 the tables
        # relied on the states without Lambda being skipped (finding 1.3).
        selected = computed_data.derived.excited_states.selected_indices[i]
        content_added = render_excited_state_transitions_table(
            section,
            computed_data,
            log_idx=i,
            indices=selected,
            layout=layout
        )
        
        if (
            isContentAdded == False 
            and content_added
        ):
            isContentAdded = True
            
    return isContentAdded


def render_ES_absorption_and_CD_spectrum(section, output_dir, computed_data: ComputedData, layout, *,
                                         pictures: PictureManifest):
    
    """Absorption and CD spectrum pictures of every TD model.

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
    log_files = computed_data.metadata.log_files
    job_types = computed_data.comp_details.general.job_type
    isContentAdded = False
    
    for log_idx, log_file in enumerate(log_files):
    
        jobs = job_types[log_idx]
        
        if (
            "td" not in jobs
        ):
            continue
        
        content_added = False
            
        # UV visible Absorption plots
        imgNameAbso = absorption_spectrum_picture(log_idx)
        if pictures.drawn(imgNameAbso):
            figure_one_col(section, imgNameAbso, taillePng="10cm", 
                caption=(f"Calculated UV-visible absorption spectrum with a Gaussian broadening (FWHM = {fwhm_text(computed_data)})."
                         + ABSORPTION_BANDS_SOURCE + dark_states_note(computed_data.results.excited_states.et_oscs[log_idx])
                         + f" (Source: {log_file})")
            , output_dir=output_dir)
            content_added = True
            
        
        # Circular dischroism plots
        imgNameCD= cd_spectrum_picture(log_idx)
        if pictures.drawn(imgNameCD):
            figure_one_col(section, imgNameCD, taillePng="10cm", 
                caption=(f"Calculated circular dichroism spectrum with a Gaussian broadening (FWHM = {fwhm_text(computed_data)})."
                         + CD_BANDS_SOURCE + cd_gauge_sentence(computed_data, log_idx)
                         + cd_disagreement_sentence(computed_data, log_idx)
                         + dark_states_note(computed_data.derived.excited_states.spectrum_rotatory_strengths[log_idx])
                         + f" (Source: {log_file})")
            , output_dir=output_dir)
            content_added = True
        elif computed_data.derived.excited_states.CD_spectrum[log_idx] is not None:
            note = chiroptical_note(computed_data, log_idx, "circular dichroism", log_file)
            if note:
                section.append(note)
                content_added = True
            
        if (
            isContentAdded == False
            and content_added
        ):
            isContentAdded = True
            
    return isContentAdded


def render_ES_EDD(section: Container, output_dir: str, computed_data: ComputedData, layout: str, *,
                  colors: SurfaceColors, pictures: PictureManifest) -> bool:
    """Density difference pictures of the selected states of every TD model.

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
    log_files = computed_data.metadata.log_files
    job_types = computed_data.comp_details.general.job_type

    isContentAdded = False
    
    for log_idx, log_file in enumerate(log_files):
        
        et_transitions = computed_data.results.excited_states.et_transitions[log_idx]
        et_sym = computed_data.results.excited_states.et_sym[log_idx]
        jobs = job_types[log_idx]
        
        if (
            "td" not in jobs
            or et_transitions is None
        ):
            continue
        
        cells = []
        shown = []      # indexes of the states with a picture, for incomplete_amplitudes_warning
        for k in range(len(et_transitions)):
            # viz_EDD names the files EDD-S<n> (singlet), EDD-T<n> (triplet), EDD-<n> (other states,
            # e.g. unrestricted), see utility_services.naming
            state = state_caption(et_sym, k)
            nomPng = edd_picture(log_idx, state_name(et_sym, k))
            pngs = pictures.views(nomPng)
            if pngs:
                cells.append((pngs, escape_latex(state) + isovalue_label(nomPng, pictures)))
                shown.append(k)
        if not cells:
            continue
        two_views = any(len(pngs) == 2 for pngs, _ in cells)
        # EDD = attachment - detachment density
        # (data_enrichment.transition_densities.difference_density, since 27/11/2026; sum of c^2
        # (rho_end - rho_start) before): positive part (output.colors.EDD, blue by default) =
        # electron, negative part (cream) = hole. Identical pictures for two states (acetone S1 and
        # T1) are expected when both are the same single excitation (16->17): the density
        # difference of a single excitation does not depend on c^2.
        caption = (escape_latex("Electron density difference (excited state minus ground state) of the excited states"
                                + (", from two points of view" if two_views else "")
                                + f". {color_of('EDD', 'positive', True, colors=colors)}: excited electron; "
                                f"{color_of('EDD', 'negative', colors=colors)}: hole. ")
                   + isovalue_rule_text("EDD", pictures) + escape_latex(f" (Source: {log_file})"))
        figure_grid(section, cells, 2 if two_views else 3, caption, escapeCaption=False, output_dir=output_dir)
        # Only the states drawn above (the selected ones, also the rows of the table): with every
        # state of the log, the warning named states without picture nor row, e.g. T4-T10 of
        # HCFClBr G09 under T1-T3 (review finding 1.10, fixed 04/12/2026).
        incomplete_amplitudes_warning(section, computed_data, log_idx, shown,
                                      "their density differences, and their d_CT and q_CT in the table, are approximate")
        isContentAdded = True
        # transition densities of the same log, after its density differences
        render_transition_densities(section, output_dir, computed_data, log_idx,
                                    computed_data.derived.excited_states.transition_dipoles[log_idx], log_file, colors=colors,
                                    pictures=pictures)

    return isContentAdded


def incomplete_amplitudes_warning(section, computed_data: ComputedData, log_idx, indices, what):
    """Paragraph naming the states of a log whose printed excitation amplitudes are incomplete
    (nto.amplitude_norm, sum X^2 - sum Y^2, below nto.X_NORM_COMPLETE_THRESHOLD), followed by what
    (the pictures and values built from them, e.g. "their density differences ... are approximate");
    nothing when they are all complete.

    Why (27/11/2026, Thomas Cauchy): measured against the density differences from all the
    amplitudes (Gaussian IOp(9/40=4), acetone and HCFClBr), those from the amplitudes printed by
    default differ by up to 21 % of the map and 35 pm of d_CT on the states whose printed
    amplitudes are incomplete (acetone S5: d_CT 100 pm instead of 65), and by at most 12 % on
    the others."""
    from quchemreport.data_enrichment.nto import X_NORM_COMPLETE_THRESHOLD
    et_transitions = computed_data.results.excited_states.et_transitions[log_idx]
    et_sym = computed_data.results.excited_states.et_sym[log_idx]
    if not et_transitions or not et_sym:
        return False
    norms = computed_data.derived.excited_states.amplitude_norms[log_idx]
    names = []
    for k in indices:
        if k >= len(et_transitions) or not et_transitions[k]:
            continue
        norm = norms[k]              # data_enrichment.excited_states.compute_amplitude_norms
        if norm is not None and norm < X_NORM_COMPLETE_THRESHOLD:       # None: no coefficient printed
            names.append(f"{state_label(et_sym, k)} ({norm:.3f})")
    if not names:
        return False
    section.append(NoEscape(r'\par\noindent{\small ' + escape_latex(
        f"The printed excitation amplitudes of {', '.join(names)} are incomplete (sum of the squared amplitudes X "
        f"minus that of the de-excitations Y, in parentheses, below {X_NORM_COMPLETE_THRESHOLD}): {what}. Rerun the "
        "excited-state calculation with all the amplitudes printed (Gaussian: IOp(9/40=4); ORCA: tprint 1e-8 "
        "in the %tddft block, with TDA).") + r'}\par\medskip'))
    return True


def printing_cutoff_sentence(limits: PrintingLimits) -> str:
    """Sentence (plain text) for the pictures or values of a log printed above a cutoff
    (data_enrichment.excited_states.printing_limits). Wording of Thomas Cauchy, 14/12/2026, with the cutoff found
    in the log (checked_print_cutoff; ORCA states it on the weight c^2) and what prints every amplitude in its
    program (parameters.PRINT_EVERY_AMPLITUDE)."""
    weight = "of weight " if limits.quantity == "weight" else ""
    how = PRINT_EVERY_AMPLITUDE.get(limits.package)
    program = {"gaussian": "Gaussian", "orca": "ORCA"}.get(limits.package, "")
    advice = f"print in {program} every amplitude with {how}" if how else "print every amplitude"
    return (f"Amplitudes {weight}below {limits.cutoff:g} not printed: approximate shapes; for more resilient "
            f"results {advice}.")


def transition_density_caption(two_views: bool, without_log: Sequence[str], source: str, emission: bool = False,
                               chiral: bool = False, *, colors: SurfaceColors, pictures: PictureManifest,
                               zero: Sequence[str] = (), printing_limits: PrintingLimits | None = None) -> str:
    """Caption (LaTeX) of the transition density pictures (render_transition_densities); zero: the
    states whose transition density is zero (drawn without surface, parameters.ZERO_FIELD); printing_limits:
    those of the log when its printing cutoff makes the transition densities approximate
    (PrintingLimits.transition_density), said with printing_cutoff_sentence."""
    positive, negative = color_of('transition_density', 'positive', colors=colors), color_of('transition_density', 'negative', colors=colors)
    states = "of the emitting states, at their optimized geometry" if emission else "of the excited states"
    text = escape_latex(
        f"Transition density (charge) {states}" + (", from two points of view" if two_views else "")
        + f", left, and transition dipole, right. Left: {positive} positive, {negative} negative. ")
    text += isovalue_rule_text("transition_density", pictures)
    text += escape_latex(
        " Right: electric transition dipole (blue arrow, "
        f"from the {negative} to the {positive} regions, through the centre of the density; 1 e.bohr = 2.54 D "
        "drawn as 4 bohr); its square gives the oscillator strength, ")
    text += r"$f = \frac{2}{3}\,\Delta E\,|\mu|^2$"
    text += escape_latex(". A blue sphere marks a forbidden transition: the dipoles of the positive and "
                         "negative regions cancel. The lengths of the arrows are proportional to the dipoles (thin "
                         "skeleton, arrows of constant thickness); their values are written in the corner, with ")
    text += r"$\odot$ / $\otimes$"
    text += escape_latex(" for an arrow pointing towards / away from the viewer (within 30 degrees of the line "
                         "of sight), the state being then also shown from a second point of view.")
    if chiral:
        text += escape_latex(
            " Magenta arrow: magnetic transition dipole m, 1 Bohr magneton drawn as 4 bohr: in common units "
            "(1 Bohr magneton = alpha/2 e.bohr) it is magnified 2/alpha = 274 times relative to the electric "
            "dipole. It is oriented so that the rotatory strength R is positive when the two arrows make an acute "
            "angle (E-M angle of Gaussian); then g = 4R/D = (4/274) x (projection of the magenta arrow on the blue "
            "one) / (length of the blue one): g(length), the g of the arrows drawn. g(velocity) = 4R(velocity)/"
            "D(velocity), D(velocity) = |p|^2/dE^2 from the velocity transition dipole p, does not depend on the "
            "origin; m and R(length) depend on the origin of the program: when the two gauges give opposite "
            "signs, the sign of g is not reliable.")
    if zero:
        # O2 T3 (3Sigma_u+ from X3Sigma_g-): zero by symmetry, Thomas Cauchy 08/12/2026
        # (studies/2026-12-08-zero-transition-density). Its sphere is at the centroid of the atoms
        # (transition_densities.density_centre, 10/12/2026): said here, since "the centre of the
        # density" of the sentence on the arrows does not exist for it.
        text += (escape_latex(f" No surface for {', '.join(zero)}: the transition density is zero everywhere "
                             "(below ") + f"$10^{{{round(np.log10(ZERO_FIELD))}}}$" + r" e/bohr$^{3}$"
                 + escape_latex("), e.g. by symmetry; its sphere is drawn at the centroid of the atoms."))
    if without_log:
        text += escape_latex(" The log gives no transition dipole: the arrows are computed from the printed "
                             f"amplitudes ({', '.join(without_log)}).")
    if printing_limits is not None:
        text += escape_latex(" " + printing_cutoff_sentence(printing_limits))
    return text + escape_latex(f" (Source: {source})")


def dissymmetry_label(r_length, r_velocity, g_length, g_velocity=None):
    """Part of the label of a chiral state (LaTeX): the dissymmetry factors g(length) and g(velocity), with
    "(sign uncertain)" when the rotatory strengths of the two gauges have opposite signs; "" without g.

    Why only g (27/11/2026, Thomas Cauchy): the rotatory strengths are in the table of the
    excited states; under the pictures, f and g are the relevant numbers (absorption and its
    dissymmetry). A first version gave R in both gauges there too. Both g since 15/12/2026 (audit finding
    F-SCI-3, Thomas Cauchy: show both g); g(length) alone, written "g", when the log gives no
    velocity dipoles."""
    def scientific(g):
        mantissa, exponent = f"{g:.1e}".split("e")
        return mantissa + r"\times10^{" + str(int(exponent)) + r"}"
    if g_length is None and g_velocity is None:
        return ""
    if g_velocity is None:
        text = r"$g = " + scientific(g_length) + r"$"
    elif g_length is None:
        text = r"$g(\mathrm{velocity}) = " + scientific(g_velocity) + r"$"
    else:
        text = (r"$g(\mathrm{length}) = " + scientific(g_length) + r"$, $g(\mathrm{velocity}) = "
                + scientific(g_velocity) + r"$")
    if r_length is not None and r_velocity is not None and r_length * r_velocity < 0:
        text += escape_latex(" (sign uncertain)")
    return text


def transition_density_warning(deviating):
    """Paragraph listing the states whose density, built from the printed amplitudes, does not
    give the transition dipole of the log (chiroptics.TRANSITION_DIPOLE_TOLERANCE)."""
    if not deviating:
        return None
    return ("Transition densities built from the excitation amplitudes printed in the log: their dipoles depart "
            "from the transition dipoles of the log for " + ", ".join(deviating) + " (relative deviation in "
            "parentheses), so their shapes are approximate. The amplitudes below the printing threshold, and the "
            "de-excitation amplitudes Y of TD-DFT, are missing. Rerun the excited-state calculation with all the "
            "amplitudes printed (Gaussian: IOp(9/40=4); ORCA: tprint 1e-8 in the %tddft block, with TDA) for exact "
            "transition densities.")


def render_transition_densities(section: Container, output_dir: str, computed_data: ComputedData, log_idx: int,
                                tdms: list | None, source: str, emission: bool = False, *,
                                colors: SurfaceColors, pictures: PictureManifest) -> bool:
    """Grid of the transition density (visualization_engine.excited_states.viz_transition_density) and transition
    dipole (visualization_engine.excited_states.viz_transition_dipole) pictures of one log, side by side for each
    state, with its oscillator strength, and the warning for the approximate densities. emission:
    pictures of the emitting state (img-log<k>-emi-..., naming); it replaces the prefix argument
    ("" or "emi-", given together with emission) on 04/12/2026 (step 9 of the review).

    Why (27/11/2026, Thomas Cauchy): the transition density shows where the transition dipole,
    hence the intensity, comes from; it replaces the overlap pictures (Oif), which were not
    in the report and lost the signs of the amplitudes (data_enrichment.transition_densities.ES_densities)."""
    from quchemreport.data_enrichment.chiroptics import TRANSITION_DIPOLE_TOLERANCE
    et_sym = computed_data.results.excited_states.et_sym[log_idx]
    et_oscs = computed_data.results.excited_states.et_oscs[log_idx]
    et_rot = computed_data.results.excited_states.et_rot[log_idx]
    r_vel = velocity_rotatory_strengths(computed_data, log_idx)
    if tdms is None or et_sym is None:
        return False
    cells, deviating, without_log, zero, chiral = [], [], [], [], False
    for k, tdm in enumerate(tdms):
        if tdm is None or k >= len(et_sym):
            continue
        state = state_caption(et_sym, k)
        density = transition_density_picture(log_idx, state_name(et_sym, k), emission)
        dipoles = transition_dipole_picture(log_idx, state_name(et_sym, k), emission)
        if not (pictures.drawn(density) and pictures.drawn(dipoles)):
            continue
        pngs = [density, dipoles]
        second = [second_view(p) for p in pngs]
        if all(pictures.drawn(p) for p in second):
            pngs += second
        label = escape_latex(state + (f": f = {et_oscs[k]:.4f}" if et_oscs is not None and k < len(et_oscs) else ""))
        label += isovalue_label(density, pictures)
        if tdm.get("magnetic") is not None:
            r_length = et_rot[k] if et_rot is not None and k < len(et_rot) else None
            r_velocity = r_vel[k] if r_vel is not None and k < len(r_vel) else None
            g = dissymmetry_label(r_length, r_velocity, tdm.get("dissymmetry_length"), tdm.get("dissymmetry_velocity"))
            if g:
                label += ", " + g
        cells.append((pngs, label))
        if zero_field_pictures([density], pictures):
            zero.append(state)
        chiral = chiral or tdm.get("magnetic") is not None
        if tdm["source"] == "grid":
            without_log.append(state)
        elif tdm["deviation"] is not None and tdm["deviation"] > TRANSITION_DIPOLE_TOLERANCE:
            deviating.append(f"{state} ({tdm['deviation']:.1f})")
    if not cells:
        return False
    two_views = any(len(pngs) == 4 for pngs, _ in cells)
    limits = computed_data.comp_details.excited_states.printing_limits[log_idx]
    caption = transition_density_caption(two_views, without_log, source, emission, chiral, colors=colors,
                                         pictures=pictures, zero=zero,
                                         printing_limits=limits if limits and limits.transition_density else None)
    # one state per row with two views, else two states (density | dipole) per row, as the NTO pairs
    figure_grid(section, cells, 1 if two_views else 2, caption, escapeCaption=False, output_dir=output_dir)
    warning = transition_density_warning(deviating)
    if warning:
        section.append(NoEscape(r'\par\noindent{\small ' + escape_latex(warning) + r'}\par\medskip'))
    return True


def render_ES_NTO(section: Container, output_dir: str, computed_data: ComputedData, layout: str, *,
                  colors: SurfaceColors, pictures: PictureManifest) -> bool:
    """NTO pair pictures of the selected states, with their weights and the completeness of the amplitudes.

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
    # The method and the completeness check were repeated for every state (one paragraph per
    # state, 11 in the acetone test series); they are now given once per TD model, with the
    # sum of X^2 of every state on one line and one warning naming the incomplete states.
    added = False
    for log_idx, states in enumerate(computed_data.derived.excited_states.nto_pairs):
        et_sym = computed_data.results.excited_states.et_sym[log_idx]
        log_file = computed_data.metadata.log_files[log_idx]
        states = [state for state in states or [] if state.pairs]
        if not states:
            continue
        cells, norms, incomplete, text_lines = [], [], [], []
        for state in states:
            # S<n> / T<n> as for the EDD (utility_services.naming); <n> for other states
            label = state_name(et_sym, state.state - 1)
            name = state_caption(et_sym, state.state - 1)
            n = state.n_amplitudes
            norms.append(f"{name} {state.x_norm:.3f} ({n} amplitude{'s' if n != 1 else ''})")
            if not state.complete:
                incomplete.append(name)
            single = len(state.pairs) == 1
            for pair_idx, pair in enumerate(state.pairs, 1):
                spin = {"alpha": r", $\alpha$", "beta": r", $\beta$"}.get(pair.spin, "")
                cell = (escape_latex(f"{name}{'' if single else f', pair {pair_idx}'}") + spin
                        + escape_latex(f": {100 * pair.weight:.1f}%"))
                hole = nto_picture(log_idx, label, pair_idx, "hole")
                electron = nto_picture(log_idx, label, pair_idx, "electron")
                if pictures.drawn(hole) and pictures.drawn(electron):
                    cells.append(([hole, electron], NoEscape(cell + isovalue_label(hole, pictures, "hole ")
                                                            + isovalue_label(electron, pictures, "electron "))))
                else:
                    text_lines.append(NoEscape(f"NTO {cell}."))
        added = True
        section.append(f"Natural transition orbitals (NTO) of {log_file}. The pairs are the singular vectors of "
                       "the printed amplitudes X + Y (X alone when the log prints no de-excitation Y: TDA, "
                       "default printing; Plasser et al., J. Chem. Phys. 2014, 141, 024106, "
                       "doi:10.1063/1.4885819), and their weights are normalized over them; on the orbitals "
                       "printed in the TD log. ")
        if norms:
            section.append("Completeness of the printed amplitudes, sum of the squared X minus that of the "
                           "de-excitations Y (1 when every amplitude is printed): " + "; ".join(norms) + ". ")
        # printed above parameters.PRINTED_AMPLITUDE_VALUES_CUTOFF (printing_limits)
        limits = computed_data.comp_details.excited_states.printing_limits[log_idx]
        if limits and limits.values:
            section.append(printing_cutoff_sentence(limits) + " ")
        if incomplete:
            section.append(bold(f"Warning: the printed excitation amplitudes of {', '.join(incomplete)} "
                                "are incomplete; their NTO weights and shapes are approximate. Rerun the "
                                "excited-state calculation with a lower printing threshold "
                                "(Gaussian: IOp(9/40=4); ORCA: tprint 1e-8 in the %tddft block). "))
        for line in text_lines:
            section.append(NoEscape(r'\par '))
            section.append(line)
        figure_grid(section, cells, 2,
                    escape_latex("Natural transition orbitals of the excited states: hole (left) and electron "
                                 f"(right) of each pair, with its weight. {color_of('NTO', 'positive', True, colors=colors)} and "
                                 f"{color_of('NTO', 'negative', colors=colors)} show opposite orbital "
                                 "phases; their absolute signs are arbitrary. ")
                    + isovalue_rule_text("NTO", pictures) + escape_latex(f" (Source: {log_file})"),
                    escapeCaption=False, output_dir=output_dir)
    return added


def fill_excited_states_section(doc: Document, output_dir: str, computed_data: ComputedData, layout: str,
                                config_output: OutputInclude, *, colors: SurfaceColors, pictures: PictureManifest) -> None:
    """Excited states section: transitions, spectra, density differences and NTO."""
    section = Section('EXCITED STATES')

    added_ES_transitions = False
    added_ES_absorption_and_CD = False
    added_ES_EDD = False
    added_ES_NTO = False
    
    # Render excited states transition for each available TD logfile
    if config_output.excited_states.transitions:
        added_ES_transitions = render_ES_transitions(section, computed_data, layout)
    
    # Render excited states Absorption and CD Spectrum for each available TD logfile
    if (
        config_output.excited_states.absorption_spectrum
        or config_output.excited_states.CD_spectrum
    ):
        added_ES_absorption_and_CD = render_ES_absorption_and_CD_spectrum(section, output_dir, computed_data, layout,
                                                                          pictures=pictures)
        # Tamm-Dancoff logs with a CD or CPL spectrum: one paragraph, here after the CD spectra when one of them
        # has its CD drawn, else in the optimized excited states section (F-SCI-3, 15/12/2026)
        logs = tda_chiroptics_logs(computed_data, pictures)
        if any(cd for _, _, cd in logs):
            section.append(tda_chiroptics_note(logs))
    
    # Render excited states EDD for each available TD logfile
    if config_output.excited_states.electron_density_difference:
        added_ES_EDD = render_ES_EDD(section, output_dir, computed_data, layout, colors=colors,
                                     pictures=pictures)

    if config_output.excited_states.natural_transition_orbitals.enabled:
        added_ES_NTO = render_ES_NTO(section, output_dir, computed_data, layout, colors=colors,
                                     pictures=pictures)
    # Spin-orbit couplings (ORCA dosoc), with the transitions
    added_ES_SOC = False
    if config_output.excited_states.transitions:
        added_ES_SOC = render_ES_SOC(section, output_dir, computed_data, layout, pictures=pictures)
    
    if (
        added_ES_transitions
        or added_ES_absorption_and_CD
        or added_ES_EDD
        or added_ES_NTO
        or added_ES_SOC
    ):
        doc.append(section)


# Spin-orbit coupling tables: triplets (rows) and singlets (columns) shown at most
SOC_TABLE_TRIPLETS = 6


SOC_TABLE_SINGLETS = 3


def render_soc_couplings(section, output_dir, computed_data: ComputedData, log_idx, layout, *,
                         pictures: PictureManifest):
    """Spin-orbit couplings of one model (ORCA ``dosoc``): table of |<Tn|H_SO|Sm>| (cm-1) for
    the lowest triplets and singlets, with the energies of the states, and the
    Jablonski-Perrin diagram (``img-log<k>-Jablonski.png``; full reports only until 10/12/2026).

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    soc = computed_data.results.excited_states.soc[log_idx]
    if not soc or not soc["socme"]:
        return False
    log_file = computed_data.metadata.log_files[log_idx]
    singlets = [{"number": 0, "energy": 0.0}] + soc["singlets"][:SOC_TABLE_SINGLETS]
    triplets = soc["triplets"][:SOC_TABLE_TRIPLETS]
    ncol = 1 + len(singlets)
    # Fixed column widths: a title cell wider than the columns would widen the last one
    width = 0.16 + 0.13 * len(singlets)
    spec = "p{0.16\\textwidth}" + (CENTERED + "{0.13\\textwidth}") * len(singlets)
    with section.create(LongTable(spec)) as table:
        # ragged title, and the definition of the norm moved under the table: the justified
        # title with the formula was stretched with large spaces
        table.add_row([MultiColumn(ncol, align=NoEscape(RAGGED + f'{{{width:.2f}\\textwidth}}'), data=NoEscape(
            r"Table. Spin-orbit couplings $|\langle T_n|H_{SO}|S_m\rangle|$ (cm$^{-1}$) between the "
            r"triplets (rows) and the singlets (columns), state energies (eV) in parentheses. "
            f"Source: {escape_latex(log_file)}"))])
        table.add_hline()
        table.add_row([""] + [NoEscape(f"S$_{s['number']}$ ({s['energy'] / CM1_PER_EV:.2f})") for s in singlets])
        table.add_hline()
        for t in triplets:
            row = [NoEscape(f"T$_{t['number']}$ ({t['energy'] / CM1_PER_EV:.2f})")]
            for s_ in singlets:
                value = soc["socme"].get((t["number"], s_["number"]))
                row.append("" if value is None else f"{value:.1f}")
            table.add_row(row)
        table.add_hline()
        table.add_row([MultiColumn(ncol, align=NoEscape(RAGGED + f'{{{width:.2f}\\textwidth}}'), data=NoEscape(
            r"\footnotesize $|\langle T_n|H_{SO}|S_m\rangle| = "
            r"\sqrt{\sum_{M_S}|\langle T_n,M_S|H_{SO}|S_m\rangle|^2}$, over the three sublevels of the triplet."))])
    picture = jablonski_picture(log_idx)
    if pictures.drawn(picture):
        figure_one_col(section, picture, taillePng="11cm", escapeCaption=False, caption=(
            "Jablonski-Perrin diagram of the vertical singlet and triplet states at the geometry of "
            f"{escape_latex(log_file)}, with the spin-orbit couplings "
            r"$|\langle T|H_{SO}|S\rangle|$ (cm$^{-1}$) of the intersystem "
            "crossings from S$_1$ (triplets below S$_1$ + 0.3 eV) and from T$_1$ to S$_0$."), output_dir=output_dir)
    return True


def render_ES_SOC(section, output_dir, computed_data: ComputedData, layout, *, pictures: PictureManifest):
    """Spin-orbit couplings of every TD model that has them (render_soc_couplings).

    Returns
    -------
    bool
        Whether something was added to the section.
    """
    added = False
    for log_idx, jobs in enumerate(computed_data.comp_details.general.job_type):
        if jobs and "td" in jobs:
            added = render_soc_couplings(section, output_dir, computed_data, log_idx, layout, pictures=pictures) or added
    return added
