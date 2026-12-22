## -*- encoding: utf-8 -*-

"""Default parameters of the computations and pictures.

GRID_STEP is the step of the grids (bohr) and GRID_MARGIN their margin around the atoms. The
defaults of YAML options and the thresholds used by several modules are written here once
(review step 3c, 29/11/2026; before, each was repeated in two to four modules): SPECTRUM_FWHM,
SELECTION_BAND_SHARE, SELECTION_MAX_STATES, DEFAULT_NPROC, IMAGE_SIZE, ISC_WINDOW_EV,
CHIRAL_ROTATORY_STRENGTH, CHIRAL_MIRROR_RMSD, GAUGE_DISAGREEMENT_THRESHOLD, SAME_GEOMETRY_ATOL, SAME_CONFORMER_RMSD,
SAME_STATE_SCF_TOLERANCE,
PRINTED_AMPLITUDE_VALUES_CUTOFF, PRINTED_AMPLITUDE_TRANSITION_DENSITY_CUTOFF, PRINT_EVERY_AMPLITUDE. DEFAULT_SURFACE_COLORS the default colours of the
iso-surfaces (output.colors overrides them: settings.surface_colors), DEFAULT_ISOVALUES and
ISOVALUE_TOLERANCE their iso-values (output.isovalues: settings.isovalue_rules), colors those of the dipole
arrows, scale the scale factors of the arrows. The camera views are chosen from the
geometry (utility_services/camera.py).
"""


## Default parameters

## Grids of the orbitals, densities and potentials (bohr). Named obk_step and obk_extand until
## 29/11/2026 (orbkit, the former grid engine, whose defaults they were).
# Step of the regular grid (spacing of the cubic voxels)
GRID_STEP = 0.075
# Margin of the grid around the atoms (the box of the atoms is enlarged by GRID_MARGIN on each side)
GRID_MARGIN = 5

## Defaults of YAML options (config.py takes them as its defaults; the code uses them when a
## model has no configuration, as in some tests)

# Full width at half maximum of the Gaussian bands of the spectra (cm-1): output.spectrum_fwhm.
# Formerly parameters.FWHM (3000, an integer: the same values) and a literal 3000.0 in config
# and state_selection.relevant_states.
SPECTRUM_FWHM = 3000.0
# Selection of the excited states, mode relevant (output.excited_states.selection): smallest
# maximum of a band, as a share of the largest maximum of the same spectrum (20 %: decision of
# Thomas Cauchy, 27/11/2026; 5 to 20 % change the selection by one state at most on the
# calibration molecules), and largest number of states kept, not the number of computed
# states (15, Thomas Cauchy, 27/11/2026: 10 was too small with absorption, CD, singlets and
# triplets). Formerly written in config, data_enrichment.excited_states.select_excited_states_indices
# and state_selection.relevant_states.
SELECTION_BAND_SHARE = 0.20
SELECTION_MAX_STATES = 15
# Threads of the grid computations: the most used when resources.nproc is omitted outside Slurm (the cores of
# the machine, at most this), and the default of Settings for direct calls. Until 15/12/2026 it was the default
# of every run: 20 threads on the 4 cores of a job without nproc, or 20 cores reserved to follow it, which keeps
# Slurm jobs waiting (Thomas Cauchy, 14/12/2026; audit finding F-ENG-3). Since then a run without nproc uses the
# cores allocated to it (execution_engine.engine.resolve_nproc). Formerly a literal 20 in compute, engine and
# generate_visualization.
DEFAULT_NPROC = 20
# Side of the (square) 3D images in pixels, output.image_size: 1200 px = 360 dpi in an 8.5 cm
# column. Formerly img_width and img_height here (always equal) and a literal in config.
IMAGE_SIZE = 1200

## Thresholds used by several modules

# Intersystem crossing: triplets within this energy above S1 (eV) are taken as reachable from
# it, by the selection of the states (data_enrichment.state_selection, with a spin-orbit
# coupling of at least SOC_MIN_CM) and in the Jablonski-Perrin diagram (spectrum_plots). Not
# calibrated: 0.3 eV is about the usual energy window of El-Sayed's rules. Formerly
# state_selection.SOC_WINDOW_EV and spectrum_plots.ISC_WINDOW.
ISC_WINDOW_EV = 0.3
# Rotatory strengths below this (10^-40 cgs) are taken as zero: a CD or CPL spectrum whose every
# |R| is below it is flat and is not drawn, and the selection of the states ignores them
# (Gaussian prints about 4e-4 for achiral molecules). Whether the molecule is chiral is decided
# by its geometry since 06/12/2026 (CHIRAL_MIRROR_RMSD, audit point A3): the R threshold let
# ORCA's noise through (up to 4.2 for acetone, achiral within 3e-4 A, known error 1.14) and
# planar biphenyl (0.17, achiral within 8.4e-4 A). Formerly compute.CHIRAL_ROTATORY_STRENGTH and
# state_selection.ROT_NOISE.
CHIRAL_ROTATORY_STRENGTH = 1.0e-3
# A geometry is achiral when, once superimposed (rotation and renumbering of equivalent atoms,
# atom_order.best_match), its mirror image is within this RMSD (Angstrom): data_enrichment.chiroptics.
# Measured on 06/12/2026 (audit point A3, validation point_A3/FINDINGS.md): achiral geometries
# optimized without symmetry up to 5.6e-3 A (acetone, ORCA 6.1), weakest chiral case 3.5e-2 A (a
# twisted dye, R up to 7.1 with Gaussian), chiral molecules 1 to 12 A. The maintainer chose
# 0.015 A (2.7 times the largest noise, 2.3 times below the weakest chiral case).
CHIRAL_MIRROR_RMSD = 0.015
# The CD or CPL spectrum of a log is flagged "gauges disagree", and the curve of the other gauge is drawn dashed,
# when a band of either curve whose height is at least this fraction of the largest |value| of its own curve has
# the opposite sign in the other curve (data_enrichment.chiroptics.gauge_disagreement). Calibrated on 14/12/2026
# (audit finding F-SCI-3, studies/2026-12-06-audits/point_fsci3/calibrate.py, calibrate.tsv, FINDINGS.md) on the
# chiral logs of tests/data and of the gauge experiment: every TDA log 58.7 to 100 % (ORCA 6.1 and Gaussian 09,
# camphor and HCFClBr), every full TD-DFT log 0 to 6.7 % (ORCA camphor_TD_full, a band at 154 nm); 10 % proposed
# and approved by Thomas Cauchy (14-15/12/2026) as the first round value above 6.7 %.
GAUGE_DISAGREEMENT_THRESHOLD = 0.10
# Two models have the same geometry for the grids (the grids of one are drawn with the atoms of
# the other: a single point of the Fukui functions, or a TD, whose own orbitals are used only at the geometry of
# the reference) when no coordinate differs by more than this (Angstrom, same orientation):
# utility_services.geometry.same_geometry, data_enrichment.excited_states._td_orbitals. The geometry tables of the report use
# a looser tolerance, generate_report.SAME_GEOMETRY_TOL (5e-4 A: they print 4 decimals), for
# another purpose: not repeating a table that would print the same numbers.
SAME_GEOMETRY_ATOL = 1e-4
# Two ground-state logs are the same conformer when, after the best superposition by rotation,
# their RMSD is below this (Angstrom, atoms in the same order; conformity.check_same_conformer).
# Measured on 06/12/2026 (audit point A2, validation point_A2/calibrate_threshold.py): the 11 real
# geometries of tests/data/geometries rotated and rounded to 4 to 6 decimals stay below 5.4e-5 A,
# to 3 decimals below 5.4e-4 A; the closest pair of distinct conformers that the nuclear
# repulsion energy does not separate (1,3-butanediol, MMFF, 1.5e-6 relative) is 0.35 A apart,
# and the mirror image of HCFClBr 1.23 A. 0.01 A is 18 times above the first and 35 below the second.
SAME_CONFORMER_RMSD = 0.01
# A log lends its orbitals to a reference without them (conformity.select_reference_data) only when their SCF
# energies agree within this (hartree): same charge, multiplicity, geometry, medium and level of theory do not
# make the same electronic state (Thomas Cauchy, 21/12/2026, with finding B1 of the Codex review of ce581b5).
# Measured on 21/12/2026 on the 161 pairs of tests/data at the ground-state geometry with the same charge,
# multiplicity, medium, level of theory, basis set and coordinates (studies/2026-12-21-same-state-scf): the same
# state agrees below 6e-12 hartree in Gaussian 09 and differs by 5.1e-6 to 7.3e-5 in ORCA between an optimization
# and a single point (noise of the final COSX integration with the SCF settings, studies/2026-12-20-reference-
# tolerance; it does not change the orbitals); another state starts at 8.9e-4: the ground state in the reaction
# field of an excited state (last SCF of a Gaussian external iteration: acetaldehyde in ethanol 8.9e-4, h2co in
# water 1.75e-3), UHF against ROHF (4.6e-3). Any value from 8.5e-5 to 8.9e-4 splits them the same way; 1e-4, a round
# value chosen by Thomas Cauchy (21/12/2026), is 1.4 times above the largest difference of the same state (and the
# MP2 / RI-MP2 pair, 8.4e-5) and 9 times below the smallest of another state. Not reference_roles.GROUND_STATE_TOLERANCE (1e-6):
# that one decides whether two energies are interchangeable in a value of the report; this one whether two logs
# describe the same wavefunction.
SAME_STATE_SCF_TOLERANCE = 1e-4
# Rotational symmetry number of a geometry (data_enrichment.thermochemistry.geometry_symmetry_number): a proper
# rotation is a symmetry of the molecule when it brings every atom within this distance (Angstrom) of an atom of the
# same element. Measured on 18/12/2026 on the 26 frequency logs of tests/data (audit finding F-SCI-5,
# validation/fsci5_20261218/FINDINGS.md): 0.01 and 0.05 A give the same symmetry numbers on all of them (acetone 2,
# biphenyl 4, planar NH3 6, camphor and HCFClBr 1); 0.15 A is too loose (acetone 3). 0.05 A keeps the geometries
# optimized without symmetry, a few 1e-3 A off (CHIRAL_MIRROR_RMSD), well inside.
SYMMETRY_TOLERANCE = 0.05
# Real frequencies (cm-1) below which the harmonic vibrational entropy is unreliable (hindered rotations,
# torsions): the reference frequency of the quasi-RRHO of Grimme (Chem. Eur. J. 2012, 18, 9955), which ORCA
# uses by default; the report lists them under the thermochemistry (audit finding F-SCI-5, 18/12/2026).
LOW_FREQUENCY_THRESHOLD = 100.0
# Printing cutoff |c| of the excitation (and de-excitation) amplitudes above which the pictures and values
# built from the printed amplitudes are approximate (data_enrichment.excited_states.printing_limits): Gaussian
# IOp(9/40=N) prints |c| > 10^-N; ORCA tprint t prints the weights c^2 > t, i.e. |c| > sqrt(t). Thomas Cauchy's
# decisions of 14/12/2026 (studies/2026-12-14-full-tddft-printing-cutoff), from the logs printed with every
# amplitude truncated as the programs print them:
# - Gaussian full TD-DFT, 65 states: at 1e-3 (IOp(9/40=3)) the density difference is within 0.8 %, Lambda
#   0.0012, d_CT 1.2 pm, the norm 2e-4, the NTO weights 0.004 (overlaps >= 0.9999), but the transition density
#   is off by 3.4 % (median) to 25 % (push-pull n = 6: thousands of amplitudes between 1e-4 and 1e-3,
#   negligible in weight, adding linearly); at 1e-4 (IOp(9/40=4)) at most 3.5 % against 1e-5;
# - TDA, ORCA 7.0 (45 states) and Gaussian 09 (25): the same at 1e-3 (ORCA tprint 1e-6): values and NTO exact
#   (density difference <= 0.9 %, d_CT <= 0.8 pm), transition density up to 15-16 %; at 1e-4 (ORCA tprint 1e-8)
#   at most 1.3 %; at the default printing (|c| 0.1, ORCA tprint 0.01) everything is off.
# Two thresholds, so that values that are almost exact are not called approximate (Thomas Cauchy).
PRINTED_AMPLITUDE_VALUES_CUTOFF = 1e-3
PRINTED_AMPLITUDE_TRANSITION_DENSITY_CUTOFF = 1e-4
# What prints every amplitude that matters (below PRINTED_AMPLITUDE_TRANSITION_DENSITY_CUTOFF), per program
# (cclib package name in lower case), said by the report when the printed amplitudes are not enough.
PRINT_EVERY_AMPLITUDE = {"gaussian": "IOp(9/40=4)", "orca": "tprint 1e-8 in the %tddft block"}


## Mayavi parameters
# Camera views: chosen from the geometry, see utility_services/camera.py

# isosurface opacity
surf_opacity = 1

# Colours of the dipole arrows (visualization_engine.excited_states.viz_transition_density, viz_transition_dipole); the
# iso-surfaces use DEFAULT_SURFACE_COLORS below. Their lengths:
# visualization_engine.excited_states.BOHR_PER_DEBYE. The overlap surface and arrow (Oif, OVDIP)
# were removed on 27/11/2026 (replaced by the transition density); the picture of the ground
# state dipole, transition dipole and charge-transfer arrows of each state (viz_dip, DIP files)
# on 06/12/2026 (shown in no report; transition dipole in the TDIP picture, charge transfer
# as d_CT and q_CT in the table).
colors = {"GSDIP" : (0.1, 0.1, 0.1),
          "ELDIP" : (0, 0.6, 1),
          "VELDIP" : (0.6, 1, 0.2),
          "MAGDIP" : (1, 0.2, 0.6),
          }

# Colours of the iso-surfaces of the 3D pictures, positive and negative parts, as "#RRGGBB";
# output.colors in the YAML overrides them (settings.surface_colors). The names are those of the
# captions of the report and of docs/manual/manual.md.
#  - MO: positive and negative lobes (the former colors["OM"] and colors["NEG"]).
#  - EDD: electron gain (excited electron) and loss (hole); the charge-transfer dipole arrow
#    (CTDIP) takes the gain colour.
#  - fukui: F+, F- and the dual descriptor (positive: electrophilic for F+ and the dual,
#    nucleophilic for F-; negative: nucleophilic for the dual).
#  - NTO: the two phases of the hole and electron orbitals. Green #0D872E and gold #F2A60D until
#    26/11/2026, replaced because they merge for red-green colour-blind readers: CIEDE2000
#    difference between them 45 in normal vision but 18 for protanopia and 27 for deuteranopia
#    (Machado 2009 simulation, severity 1). The blue-grey of the oleron map (Crameri) and the
#    cream differ mainly in lightness and stay at 44-47 in the four visions.
# Negative surfaces of MO, EDD, fukui and NTO: cream #FFEBDC instead of almost white (#F2E6ED,
# fukui #F2F2F2), so
# that a small lobe is not taken for a hydrogen (pure white spheres, Atoms_properties.csv):
# CIEDE2000 to white 9.9 instead of 8.2, 8.4-10.4 for colour-blind readers instead of 4.6-7.8.
# #FFF3F0 (asked first) was closer to white (5.6) and looked like the hydrogens. Pairs with
# the cream: MO 64-77, EDD 34-48, NTO 44-47 in the four visions (26/11/2026).
# Hexadecimal values: the former tuples (0.4, 0, 0.235)... moved by less than 0.002.
# MO positive: Tyrian purple (#66023C in the usual tables).
DEFAULT_SURFACE_COLORS = {
    "MO":    {"positive": ("#66003C", "purple"), "negative": ("#FFEBDC", "cream")},
    "EDD":   {"positive": ("#008080", "blue"),   "negative": ("#FFEBDC", "cream")},
    "fukui": {"positive": ("#008080", "blue"),   "negative": ("#FFEBDC", "cream")},
    "NTO":   {"positive": ("#5B6A8F", "blue-grey"), "negative": ("#FFEBDC", "cream")},
    # charge transition density (chiroptics.transition_dipole): the orange of the former overlap
    # pictures (Oif), with the cream of the other negative surfaces
    "transition_density": {"positive": ("#F28000", "orange"), "negative": ("#FFEBDC", "cream")},
}

# Iso-values of the iso-surfaces of the 3D pictures, per kind (the kinds of
# DEFAULT_SURFACE_COLORS; the dual descriptor follows fukui): (value, min_share, max_share).
# One common +/-value for both signs, kept while the surfaces enclose between min_share and
# max_share (fractions) of psi^2 (orbitals: MO, NTO) or of |f| (densities: EDD, transition
# density, Fukui functions, dual descriptor); beyond, the iso-value enclosing the bound
# (data_enrichment.isovalues). Values in atomic units: bohr^-3/2 for the orbitals, e/bohr^3
# for the densities. output.isovalues in the YAML overrides them (settings.isovalue_rules).
# Thomas Cauchy's decision of 08/12/2026 from the iso-value study (442 pictures, picture
# boards): docs/decisions/2026-12-08-isovalues.md.
DEFAULT_ISOVALUES = {
    "MO":                 (0.05, 0.30, 0.80),
    "NTO":                (0.05, 0.30, 0.80),
    "EDD":                (0.0025, 0.15, 0.50),
    "transition_density": (0.0025, 0.15, 0.50),
    "fukui":              (0.0025, 0.15, 0.50),
}

# A bound moves the iso-value only when the iso-value of the bound differs from the fixed value by
# more than this fraction of it (5 %, Thomas Cauchy, 08/12/2026): the study had pictures moved
# from 0.05 to 0.0495 or 0.0498 (acetone LUMO+1, push-pull n = 8 HOMO), an invisible change
# that the caption would have flagged.
ISOVALUE_TOLERANCE = 0.05

# A field whose largest absolute value is below ZERO_FIELD (e/bohr^3 or bohr^-3/2) is zero: no
# iso-surface, and the label of the picture says so (data_enrichment.isovalues). Why (08/12/2026,
# Thomas Cauchy, studies/2026-12-08-zero-transition-density): the transition density of T3 of O2
# (Gaussian, 3Sigma_u+, zero by symmetry) is 4e-17 everywhere, and any share rule drew numerical noise (rule of
# 08/12/2026: "+/-1.04e-17, 18 %"). With all its amplitudes ORCA gives 2e-8 for the same state;
# the smallest real field of the iso-value study (442 pictures) has a maximum of 1.06e-2.
ZERO_FIELD = 1e-6


def hex_to_rgb(value):
    """(r, g, b) in 0-1 of "#RRGGBB"."""
    return tuple(int(value[i:i + 2], 16) / 255.0 for i in (1, 3, 5))


def color_name(rgb):
    """Plain English name of a colour (r, g, b in 0-1) for the captions, when the YAML gives
    a colour by its value only: grey levels by lightness, otherwise the hue (HLS) with "light",
    "dark" or "greyish". Coarse on purpose: a caption needs "pink" or "dark blue", not a
    shade; output.colors.<kind>.<sign>_name gives an exact name."""
    import colorsys
    hue, light, sat = colorsys.rgb_to_hls(*rgb)
    if max(rgb) - min(rgb) < 0.08:
        return next(name for limit, name in ((0.15, "black"), (0.3, "dark grey"), (0.6, "grey"),
                                             (0.85, "light grey"), (1.01, "white")) if light < limit)
    base = next(name for limit, name in _HUES if hue * 360 < limit)
    if base == "red" and light > 0.7:
        base = "pink"
    elif base == "pink" and light < 0.45:
        base = "purple"
    if base in ("orange", "yellow") and light > 0.9:
        return "cream"
    shade = "light " if light > 0.75 else "dark " if light < 0.3 else ""
    return shade + ("greyish " if sat < 0.3 else "") + base


# Upper limits of the hues (degrees) of color_name
_HUES = ((15, "red"), (40, "orange"), (65, "yellow"), (160, "green"), (200, "teal"),
         (250, "blue"), (290, "purple"), (345, "pink"), (361, "red"))

# TODO : 
THRESHOLD_IR_INTENSITIES = 50.0
