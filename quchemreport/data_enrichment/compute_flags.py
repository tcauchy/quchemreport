"""Which computations to run, from the parts of the report asked in the YAML file.

Computations on grids are long: only those needed by the requested outputs are run.
COMPUTE_FLAG_RULES links each flag of ComputeFlags to one or more options of
``output.include``; a flag is on when at least one of its options is true.
"""

from dataclasses import dataclass, fields
from quchemreport.config.config import Config


@dataclass
class ComputeFlags:
    """Computations to run (one boolean per computation step of data_enrichment.compute and
    visualization_engine.generate_visualization).
    """
    compute_molecule_representations: bool = True
    compute_all_MO_labels_and_indexes: bool = True
    compute_MO_diagrams: bool = True
    compute_MEP_maps: bool = True
    compute_population_analysis_indices: bool = True
    compute_CDFT_global_indices: bool = True
    compute_fukui_functions: bool = True
    compute_ES_absorption_spectrum: bool = True
    compute_ES_CD_spectrum: bool = True
    compute_ES_transitions_and_EDD: bool = True
    compute_ES_NTO: bool = True
    compute_optimized_ES_emission_spectrum: bool = True
    compute_optimized_ES_CPL_spectrum: bool = True
    compute_optimized_ES_transitions_and_EDD: bool = True
    # Pictures of the density differences, transition densities and transition dipoles: their own
    # option. The grids are computed for the transitions too (Lambda, d_CT, q_CT); until 10/12/2026 the
    # pictures followed the computation and were drawn without being shown (21 for H2CO with
    # electron_density_difference false; Thomas Cauchy, validation/audits_20261206/point_layout/PLAN.md:
    # the transition density and dipole pictures go with the density difference, no option of their own)
    draw_ES_EDD_pictures: bool = True
    draw_optimized_ES_EDD_pictures: bool = True


# COMPUTE_FLAG_RULES links each ComputeFlags field to one or more attribute paths
# inside config.output.include. For each flag, if any of the specified config
# attributes are True, the flag is set to True; otherwise, it is False.
# This provides a clear and editable way to control which computation steps
# are activated based on user-selected outputs.
COMPUTE_FLAG_RULES = {
    "compute_molecule_representations": ["molecule.molecule_representation"],
    "compute_all_MO_labels_and_indexes": [
        "wavefunction.MO_analysis.energies",
        "wavefunction.MO_analysis.MO_diagrams"
    ],
    "compute_MO_diagrams": ["wavefunction.MO_analysis.MO_diagrams"],
    "compute_MEP_maps": ["wavefunction.MEP_maps"],
    "compute_population_analysis_indices": ["wavefunction.population_analysis"],
    "compute_CDFT_global_indices": ["reactivity.CDFT_indices"],
    "compute_fukui_functions": ["reactivity.fukui_functions"],
    "compute_ES_absorption_spectrum": ["excited_states.absorption_spectrum"],
    "compute_ES_CD_spectrum": ["excited_states.CD_spectrum"],
    "compute_ES_transitions_and_EDD": [
        "excited_states.transitions",
        "excited_states.electron_density_difference"
    ],
    "compute_ES_NTO": ["excited_states.natural_transition_orbitals.enabled"],
    "compute_optimized_ES_emission_spectrum": ["optimized_excited_states.emission_spectrum"],
    "compute_optimized_ES_CPL_spectrum": ["optimized_excited_states.CPL_spectrum"],
    "compute_optimized_ES_transitions_and_EDD": [
        "optimized_excited_states.transitions",
        "optimized_excited_states.electron_density_difference"
    ],
    "draw_ES_EDD_pictures": ["excited_states.electron_density_difference"],
    "draw_optimized_ES_EDD_pictures": ["optimized_excited_states.electron_density_difference"],
}


def get_value_from_path(root, path: str):
    """Value of a dotted attribute path, e.g. ``"wavefunction.MEP_maps"`` of ``output.include``."""
    current = root
    for part in path.split('.'):
        current = getattr(current, part)
    return current


def resolve_compute_flags(config: Config) -> ComputeFlags:
    """Compute flags from the options of ``output.include``.

    Parameters
    ----------
    config : Config

    Returns
    -------
    ComputeFlags

    Raises
    ------
    ValueError
        COMPUTE_FLAG_RULES and ComputeFlags do not have the same fields (programming error).
    RuntimeError
        A path of COMPUTE_FLAG_RULES is not an option of the configuration.
    """
    include = config.output.include

    expected_fields = {f.name for f in fields(ComputeFlags)}
    rule_keys = set(COMPUTE_FLAG_RULES.keys())

    missing = expected_fields - rule_keys
    extra = rule_keys - expected_fields

    if missing:
        raise ValueError(f"Missing compute rules for: {missing}")
    if extra:
        raise ValueError(f"Unknown compute rules (not in ComputeFlags): {extra}")

    computed_values = {}

    for key, paths in COMPUTE_FLAG_RULES.items():
        if not isinstance(paths, list):
            paths = [paths]

        values = []
        for path in paths:
            try:
                val = get_value_from_path(include, path)
            except AttributeError as e:
                raise RuntimeError(f"Invalid path '{path}' for flag '{key}': {e}")
            values.append(val)

        computed_values[key] = any(values)

    return ComputeFlags(**computed_values)
