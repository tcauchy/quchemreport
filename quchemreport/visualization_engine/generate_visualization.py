"""Pictures of the report, from the ComputedData object.

generate_visualization draws, for the outputs asked in the YAML file (ComputeFlags), the 3D
pictures (scene_3d), the spectra (spectrum_plots) and their text files (spectrum_text), in the output
folder. File names follow the convention of docs/architecture.md: ``img-log<k>-<content>.png``
with k the model index plus one; pictures of the reference only (Fukui functions) have no
number. The report reads the same names (the section modules of report_generator).
"""

import dataclasses
import os
from collections.abc import Sequence

from numpy.typing import ArrayLike

from quchemreport.config.config import Config
from quchemreport.data_enrichment.compute_flags import ComputeFlags
from quchemreport.utility_services.computed_data import ComputedData, config_logfile
from quchemreport.visualization_engine import (excited_states, molecule, reactivity, scene_3d, spectrum_plots,
                                                spectrum_text, wavefunction, written)
from quchemreport.utility_services.errors import QuchemreportError
from quchemreport.utility_services.picture_manifest import PictureManifest
from quchemreport.data_enrichment import orbitals_on_grid
from quchemreport.utility_services.settings import ImageSettings, Settings, SpectrumSettings
from quchemreport.utility_services import naming
from quchemreport.utility_services.naming import emitting_state_index, state_label
from quchemreport.data_enrichment.isovalues import nto_pictures_drawn
from quchemreport.data_enrichment.mep_surface import MEP_SURFACE_ISOVALUE
from quchemreport.utility_services import messages


def generate_molecule_representation(
    computed_data: ComputedData, 
    nuclear_repulsion_energy_from_xyz: float | None, elements_3D_coords: ArrayLike,
    atom_pairs: Sequence[tuple[int, int]], atoms_Z: Sequence[int],
    log_idx: int, sources: str = "N/A", *, images: ImageSettings
) -> None:
    
    """Topology picture of one model (``img-log<k>-TOPOLOGY.png``).

    Parameters
    ----------
    computed_data : ComputedData
    nuclear_repulsion_energy_from_xyz : float
        Only checked for presence (a model without geometry gives no picture).
    elements_3D_coords, atom_pairs, atoms_Z :
        Geometry, bonds and atomic numbers of the model.
    log_idx : int
        Model index.
    sources : str, optional
        Log files of the group, for the message.
    images : ImageSettings
        Settings of the pictures.
    """
    output_dir = computed_data.metadata.output_dir
    
    if (
        nuclear_repulsion_energy_from_xyz is not None
        and elements_3D_coords is not None
        and atom_pairs is not None
        and atoms_Z is not None
    ):
        molecule.viz_topology(
            elements_3D_coords,
            atom_pairs,
            atoms_Z,
            file_name=output_dir + naming.topology_picture(log_idx), images=images
        )
        messages.info(f"Picture generated for one topology (Source: {sources})")

def output_ground_state_dipole(computed_data: ComputedData, convention: str, images: ImageSettings) -> None:
    """Picture of the ground-state dipole moment of the reference (molecule.viz_ground_state_dipole), when its
    log gives the moments (cclib moments: [origin (Angstrom), dipole (Debye), ...])."""
    ref_id = computed_data.metadata.ref_log_file_idx
    if ref_id is None:
        return
    moments = computed_data.results.wavefunction.moments[ref_id]
    if not moments or len(moments) < 2 or moments[1] is None:
        messages.warning("no ground-state dipole moment in the log of the reference: no dipole picture.")
        return
    molecule.viz_ground_state_dipole(computed_data.results.geometry.elements_3D_coords[ref_id],
                       computed_data.molecule.connectivity.atom_pairs[ref_id],
                       computed_data.molecule.atoms_Z[ref_id], moments[1], moments[0], convention,
                       file_name=computed_data.metadata.output_dir + naming.ground_state_dipole_picture(ref_id),
                       images=images)
    messages.info("Picture of the ground-state dipole moment generated.")


def output_molecule_representations(computed_data: ComputedData, images: ImageSettings) -> None:
    """One topology picture per group of models with the same topology."""
    log_files = computed_data.metadata.log_files

    all_nuclear_repulsion_energy_from_xyz = computed_data.results.geometry.nuclear_repulsion_energy_from_xyz
    all_elements_3D_coords = computed_data.results.geometry.elements_3D_coords
    all_atom_pairs = computed_data.molecule.connectivity.atom_pairs
    all_atoms_Z = computed_data.molecule.atoms_Z

    # Generate an image by groups of topology
    groups = computed_data.derived.molecule.topology_groups
    for group in groups:
        
        # Skip if no data
        if group is None:
            continue
        
        # Idx of the base log of the group
        base_log_idx = group[0]

        nuclear_repulsion_energy_from_xyz = all_nuclear_repulsion_energy_from_xyz[base_log_idx]
        elements_3D_coords = all_elements_3D_coords[base_log_idx]
        atom_pairs = all_atom_pairs[base_log_idx]
        atoms_Z = all_atoms_Z[base_log_idx]

        sources = ", ".join([log_files[i] for i in group])
        generate_molecule_representation(
            computed_data,
            nuclear_repulsion_energy_from_xyz,
            elements_3D_coords,
            atom_pairs,
            atoms_Z,
            base_log_idx,
            sources=sources,
            images=images
        )


def output_MO_diagrams(computed_data: ComputedData, images: ImageSettings) -> dict:
    
    """Pictures of the requested orbitals of the reference (one set per spin if unrestricted)."""
    drawn = {}
    ref_id = computed_data.metadata.ref_log_file_idx
    output_dir = computed_data.metadata.output_dir
    
    MO_data = computed_data.derived.wavefunction.MO_analysis.MO_diagrams
    elements_3D_coords = computed_data.results.geometry.elements_3D_coords[ref_id]
    atom_pairs = computed_data.molecule.connectivity.atom_pairs[ref_id]
    atoms_Z = computed_data.molecule.atoms_Z[ref_id]
    
    if (
        MO_data.alpha is not None
        or MO_data.beta is not None
        or MO_data.restricted is not None
    ):
        messages.info("\nGenerating MO Diagrams ...")
    
    # Generate visualization of the MO Diagrams for unrestricted calculation
    if MO_data.alpha is not None:
            drawn.update(wavefunction.viz_MO(
                MO_data.alpha.discretized_MO_voxels, 
                MO_data.alpha.grid_X, 
                MO_data.alpha.grid_Y, 
                MO_data.alpha.grid_Z,
                elements_3D_coords,
                atom_pairs,
                atoms_Z,
                file_names=[output_dir + naming.mo_picture(ref_id, label) for label in MO_data.alpha.labels],
            isovalues=MO_data.alpha.isovalues,
                images=images
            ))
            messages.info("Generation of the image for Alpha MO Diagram done")
            
    if MO_data.beta is not None:
        drawn.update(wavefunction.viz_MO(
            MO_data.beta.discretized_MO_voxels, 
            MO_data.beta.grid_X, 
            MO_data.beta.grid_Y, 
            MO_data.beta.grid_Z,
            elements_3D_coords,
            atom_pairs,
            atoms_Z,
            file_names=[output_dir + naming.mo_picture(ref_id, label) for label in MO_data.beta.labels],
            isovalues=MO_data.beta.isovalues,
            images=images
        ))
        messages.info("Generation of the image for Beta MO Diagram done")
    
    # Generate visualization of the MO Diagram for restricted calculation
    if MO_data.restricted is not None:
        drawn.update(wavefunction.viz_MO(
            MO_data.restricted.discretized_MO_voxels, 
            MO_data.restricted.grid_X, 
            MO_data.restricted.grid_Y, 
            MO_data.restricted.grid_Z, 
            elements_3D_coords,
            atom_pairs,
            atoms_Z,
            file_names=[output_dir + naming.mo_picture(ref_id, label) for label in MO_data.restricted.labels],
            isovalues=MO_data.restricted.isovalues,
            images=images
        ))
        messages.info("Generation of the image for restricted MO Diagram done")
    return drawn



def output_MEP_maps(computed_data: ComputedData, images: ImageSettings) -> None:
    
    """MEP picture and colour bar of the reference, with the extrema markers and the colour range."""
    ref_id = computed_data.metadata.ref_log_file_idx
    output_dir = computed_data.metadata.output_dir
    
    elements_3D_coords = computed_data.results.geometry.elements_3D_coords[ref_id]
    atom_pairs = computed_data.molecule.connectivity.atom_pairs[ref_id]
    atoms_Z = computed_data.molecule.atoms_Z[ref_id]
    
    # Skip if data is missing
    if (
        elements_3D_coords is None
        or atom_pairs is None
        or atoms_Z is None
    ):
        return
    
    rho = computed_data.derived.wavefunction.MEP_maps.rho_voxels
    MEP = computed_data.derived.wavefunction.MEP_maps.MEP_voxels
    grid_X = computed_data.derived.wavefunction.MEP_maps.grid_X
    grid_Y = computed_data.derived.wavefunction.MEP_maps.grid_Y
    grid_Z = computed_data.derived.wavefunction.MEP_maps.grid_Z
    
    if (
        rho is not None
        and MEP is not None
        and grid_X is not None
        and grid_Y is not None
        and grid_Z is not None
    ):
        messages.info("\nGenerating MEP Map ...")
        wavefunction.viz_MEP(
            rho,
            MEP,
            grid_X,
            grid_Y,
            grid_Z,
            elements_3D_coords,
            atom_pairs,
            atoms_Z,
            file_name=output_dir + naming.mep_picture(ref_id),
            colorbar_file_name=output_dir + naming.mep_colorbar_picture(ref_id),
            isovalue=computed_data.derived.wavefunction.MEP_maps.surface_isovalue or MEP_SURFACE_ISOVALUE,
            extrema=computed_data.derived.wavefunction.MEP_maps.surface_extrema,
            color_range=computed_data.derived.wavefunction.MEP_maps.color_range, images=images
        )
        messages.info("Generation of the MEP Map image done")


def output_fukui_functions(computed_data: ComputedData, images: ImageSettings) -> dict:
    
    """Pictures of f+ (SP plus), f- (SP minus) and of the dual descriptor, when computed."""
    drawn = {}
    ref_id = computed_data.metadata.ref_log_file_idx
    output_dir = computed_data.metadata.output_dir
    
    elements_3D_coords = computed_data.results.geometry.elements_3D_coords[ref_id]
    atom_pairs = computed_data.molecule.connectivity.atom_pairs[ref_id]
    atoms_Z = computed_data.molecule.atoms_Z[ref_id]
    
    # Skip if data is missing
    if (
        elements_3D_coords is None
        or atom_pairs is None
        or atoms_Z is None
    ):
        return drawn
    
    messages.info("")
    
    # Generate the output of the fukui functions for the SP Plus if the data is available
    f_plus  = computed_data.derived.reactivity.fukui_functions.f_plus
    if f_plus is not None:
        
        delta_rho_SPp = f_plus.voxels
        grid_X_SPp = f_plus.grid_X
        grid_Y_SPp = f_plus.grid_Y
        grid_Z_SPp = f_plus.grid_Z
        
        if (
            delta_rho_SPp is not None
            and grid_X_SPp is not None
            and grid_Y_SPp is not None
            and grid_Z_SPp is not None
        ):
            messages.info("Generating the image for Fukui SP Plus ...")
            drawn.update(reactivity.viz_fukui_function(
                delta_rho_SPp,
                grid_X_SPp,
                grid_Y_SPp,
                grid_Z_SPp,
                elements_3D_coords,
                atom_pairs,
                atoms_Z,
                file_name=output_dir + naming.fukui_picture("f_plus"), isovalue=f_plus.isovalue, images=images
            ))
            messages.info("Generation of the image for Fukui SP Plus done")
    
    # Generate the output of the fukui functions for the SP Minus if the data is available
    f_minus = computed_data.derived.reactivity.fukui_functions.f_minus
    if f_minus is not None:
        
        delta_rho_SPm = f_minus.voxels
        grid_X_SPm = f_minus.grid_X
        grid_Y_SPm = f_minus.grid_Y
        grid_Z_SPm = f_minus.grid_Z
        
        if (
            delta_rho_SPm is not None
            and grid_X_SPm is not None
            and grid_Y_SPm is not None
            and grid_Z_SPm is not None
        ):
            messages.info("Generating the image for Fukui SP Minus ...")
            drawn.update(reactivity.viz_fukui_function(
                delta_rho_SPm,
                grid_X_SPm,
                grid_Y_SPm,
                grid_Z_SPm,
                elements_3D_coords,
                atom_pairs,
                atoms_Z,
                file_name=output_dir + naming.fukui_picture("f_minus"), isovalue=f_minus.isovalue, images=images
            ))
            messages.info("Generation of the image for Fukui SP Minus done")
    
    # Generate the output of the fukui functions for the Dual if the data is available
    f_dual = computed_data.derived.reactivity.fukui_functions.dual_descriptor
    if f_dual is not None:
        
        delta_rho_dual = f_dual.voxels
        grid_X_dual = f_dual.grid_X
        grid_Y_dual = f_dual.grid_Y
        grid_Z_dual = f_dual.grid_Z
        
        if (
            delta_rho_dual is not None
            and grid_X_dual is not None
            and grid_Y_dual is not None
            and grid_Z_dual is not None
        ):
            messages.info("Generating the image for Fukui Dual ...")
            drawn.update(reactivity.viz_dual_descriptor(
                delta_rho_dual,
                grid_X_dual,
                grid_Y_dual,
                grid_Z_dual,
                elements_3D_coords,
                atom_pairs,
                atoms_Z,
                file_name=output_dir + naming.dual_descriptor_picture(), isovalue=f_dual.isovalue, images=images
            ))
            messages.info("Generation of the image for Fukui Dual done")
    return drawn



def _gauge_pair(gauge):
    """(gauge of the curve, other gauge) for the legend of a CD or CPL picture; None without gauge."""
    return {"velocity": ("velocity", "length"), "length": ("length", "velocity")}.get(gauge)


def output_ES_absorption_and_CD_spectrum(computed_data: ComputedData, do_cd: bool, do_abso: bool,
                                         spectra: SpectrumSettings) -> None:
    
    """Absorption and CD spectra (pictures and text files) of every TD model.

    Parameters
    ----------
    computed_data : ComputedData
    do_cd, do_abso : bool
    """
    output_dir = computed_data.metadata.output_dir
    log_files = computed_data.metadata.log_files
    
    messages.info("")
    
    for log_idx, log_file in enumerate(log_files):
    
        et_energies = computed_data.results.excited_states.et_energies[log_idx]
        # sticks of the gauge of the curve (chiroptics.spectrum_rotatory_strengths, 15/12/2026)
        et_rotats = computed_data.derived.excited_states.spectrum_rotatory_strengths[log_idx]
        et_oscs = computed_data.results.excited_states.et_oscs[log_idx]
        
        absorption_spectrum = computed_data.derived.excited_states.absorption_spectrum[log_idx]
        CD_spectrum = computed_data.derived.excited_states.CD_spectrum[log_idx]
        xvalues = computed_data.derived.excited_states.xvalues[log_idx]
        
        # Skip if no data
        if (
            absorption_spectrum is None
            or len(absorption_spectrum) == 0
            or xvalues is None
            or et_energies is None
        ):
            continue
    
        
        # Output calculated CD spectra in text files and figures, for a chiral geometry with a
        # rotatory strength above the noise only (chiroptics.compute_chirality, audit point A3,
        # 06/12/2026; the report says why it is missing)
        draw_cd = (do_cd and CD_spectrum is not None and len(CD_spectrum) != 0
                   and et_rotats is not None and computed_data.derived.excited_states.chiroptical[log_idx])
        if draw_cd:
            # Write both Absorption and Circular dichroism spectra in text file to compare with experimental data
            # (and the CD of the other gauge, always, for the user's own plots: F-SCI-3, 15/12/2026)
            derived = computed_data.derived.excited_states
            gauge = derived.spectrum_gauge[log_idx]
            CD_other = derived.CD_spectrum_other_gauge[log_idx]
            spectrum_text.textfile_absorption_and_CD(xvalues, absorption_spectrum, CD_spectrum, file_name=output_dir+f"log{log_idx + 1}-",
                                                     CDother=CD_other, gauge=gauge)
            # IF CD plot CD spectrum, with the curve of the other gauge dashed when the two disagree
            spectrum_plots.plot_CD(et_energies, et_rotats, xvalues, CD_spectrum,
                              file_name=output_dir + naming.cd_spectrum_picture(log_idx), spectra=spectra,
                              other=CD_other if derived.CD_gauges_disagree[log_idx] else None,
                              gauges=_gauge_pair(gauge))
            messages.info(f"Circular dichroism spectrum done for {log_file}.")
        
        # Output calculated Absorption spectra in text files and figures
        if (
            do_abso
            and et_oscs is not None
        ):
            # If no CD write only Absorption spectrum in text file to compare with experimental data
            # (no CD spectrum: none asked, none computed, or an achiral molecule)
            if not draw_cd:
                spectrum_text.textfile_absorption(xvalues, absorption_spectrum, file_name=output_dir+f"log{log_idx + 1}-")       

            # Plotting UV spectrum 
            spectrum_plots.plot_absorption(et_energies, et_oscs, xvalues, absorption_spectrum,
                              file_name=output_dir + naming.absorption_spectrum_picture(log_idx), spectra=spectra)
            messages.info(f"Absorption spectrum done for {log_file}.")


def output_ES_EDD_and_transition_density(computed_data: ComputedData, images: ImageSettings) -> dict:
    
    """Density difference, overlap and dipole pictures of the selected states of every TD model."""
    drawn = {}
    ref_id = computed_data.metadata.ref_log_file_idx
    output_dir = computed_data.metadata.output_dir
    log_files = computed_data.metadata.log_files
    
    elements_3D_coords = computed_data.results.geometry.elements_3D_coords[ref_id]
    atom_pairs = computed_data.molecule.connectivity.atom_pairs[ref_id]
    atoms_Z = computed_data.molecule.atoms_Z[ref_id]
    
    for log_idx, _ in enumerate(log_files):
    
        et_transitions = computed_data.results.excited_states.et_transitions[log_idx]
        et_oscs = computed_data.results.excited_states.et_oscs[log_idx]
        et_sym = computed_data.results.excited_states.et_sym[log_idx]
        
        ES_densities = computed_data.derived.excited_states.ES_densities[log_idx]
        grid_X = computed_data.derived.excited_states.grid_X[log_idx]
        grid_Y = computed_data.derived.excited_states.grid_Y[log_idx]
        grid_Z = computed_data.derived.excited_states.grid_Z[log_idx]
        Tozer_lambda = computed_data.derived.excited_states.Tozer_lambda[log_idx]
        
        # Skip if data is missing. Not the rotatory strengths, which these pictures do not use:
        # a log without them (cclib reading none) lost its EDD, transition density and dipole
        # pictures until 28/11/2026 (review finding 1.9).
        if (
            elements_3D_coords is None
            or atom_pairs is None
            or atoms_Z is None
            or et_transitions is None
            or et_oscs is None
            or et_sym is None
            or ES_densities is None
            or grid_X is None
            or grid_Y is None
            or grid_Z is None
            or Tozer_lambda is None
        ):
            continue
        
        # Skip if et_transitions is empty
        if (len(et_transitions) == 0):
            continue
        
        messages.info("")
        
        for k, _ in enumerate(et_transitions):
            
            # Skip if no Tozer_lambda computed
            # Only print the visualization of the user-selected excited state
            if (
                Tozer_lambda[k] is None
            ):
                continue
            
            messages.info(f"Excited State EDD visualization in progress for {state_label(et_sym, k)}")
            discretized_EDD_voxels = [ES_densities[k].edd]
            drawn.update(excited_states.viz_EDD(
                discretized_EDD_voxels,
                grid_X,
                grid_Y,
                grid_Z,
                elements_3D_coords,
                atom_pairs,
                atoms_Z,
                file_names=[output_dir + naming.edd_picture(log_idx, state_label(et_sym, k))],
                isovalues=[ES_densities[k].edd_isovalue], images=images
            )) 
            
            # Transition density with its transition dipole (every allowed state; the overlap
            # picture Oif it replaces was only drawn for chiral molecules)
            tdms = computed_data.derived.excited_states.transition_dipoles[log_idx]
            tdm = tdms[k] if tdms is not None else None
            if tdm is not None:
                messages.info(f"Transition density visualization in progress for {state_label(et_sym, k)}")
                drawn.update(excited_states.viz_transition_density([ES_densities[k].transition_density], grid_X, grid_Y, grid_Z,
                                     elements_3D_coords, atom_pairs, atoms_Z,
                                     file_names=[output_dir + naming.transition_density_picture(
                                         log_idx, state_label(et_sym, k))],
                                     vectors=[tdm["dipole"], tdm.get("magnetic")],
                                     isovalues=[ES_densities[k].transition_density_isovalue], images=images))
                excited_states.viz_transition_dipole(elements_3D_coords, atom_pairs, atoms_Z, tdm["dipole"],
                                     tdm["centre"], magnetic=tdm.get("magnetic"),
                                     file_name=output_dir + naming.transition_dipole_picture(
                                         log_idx, state_label(et_sym, k)),
                                     images=images)
    return drawn



def output_optimized_ES_emission_and_CPL_spectrum(computed_data: ComputedData, config: Config, do_emi: bool,
                                                   do_CPL: bool, spectra: SpectrumSettings) -> None:
    
    """Emission and CPL spectra (pictures and text files) of every optimized excited state.

    Parameters
    ----------
    computed_data : ComputedData
    config : Config
    do_emi, do_CPL : bool
    """
    log_files = computed_data.metadata.log_files
    job_types = computed_data.comp_details.general.job_type
    output_dir = computed_data.metadata.output_dir
    
    for log_idx,log_file in enumerate(log_files):
        
        jobs = job_types[log_idx]
        
        if not any("_es" in jb for jb in jobs):
            continue
        
        emi_state = config_logfile(config, computed_data, log_idx).excited_state_number
        if emi_state is None:
            # Invalid emi_state so it will stop when checking the emi_index
            emi_state = -1
        
        et_energy = computed_data.results.excited_states.et_energies[log_idx]
        et_osc = computed_data.results.excited_states.et_oscs[log_idx]
        # the gauge of the CPL curve (chiroptics.spectrum_rotatory_strengths, 15/12/2026)
        et_rot = computed_data.derived.excited_states.spectrum_rotatory_strengths[log_idx]

        # Skip if data is missing
        if (
            et_energy is None
            or et_osc is None
        ):
            continue

        emi_index = emitting_state_index(emi_state, len(et_energy))
        if emi_index is None:      # said once by conformity.check_emitting_states (step 11.3)
            continue
        
        emi_energy = et_energy[emi_index]
        emi_osc = et_osc[emi_index]
        
        if et_rot is not None:
            emi_rotat = et_rot[emi_index]
        else:
            emi_rotat = 0.0
        
        xvalues = computed_data.derived.optimized_excited_states.xvalues[log_idx]
        emission_spectrum = computed_data.derived.optimized_excited_states.emission_spectrum[log_idx]
        CPL_spectrum = computed_data.derived.optimized_excited_states.CPL_spectrum[log_idx]
        # the CPL of the other gauge (F-SCI-3, 15/12/2026): text file always, dashed curve when they disagree
        CPL_other = computed_data.derived.optimized_excited_states.CPL_spectrum_other_gauge[log_idx]
        gauge = computed_data.derived.excited_states.spectrum_gauge[log_idx]
        
        # Skip if no data
        if (
            emission_spectrum is None
            or len(emission_spectrum) == 0
            or xvalues is None
        ):
            continue
        
        # CPL for a chiral molecule only, as the CD spectra
        draw_cpl = (do_CPL and CPL_spectrum is not None and len(CPL_spectrum) != 0
                    and et_rot is not None and computed_data.derived.excited_states.chiroptical[log_idx])
        if (
            do_emi
        ):
            if draw_cpl:
                # Write both Emission and CPL spectra in text file to compare with experimental data
                spectrum_text.textfile_emission_and_CPL(xvalues, emission_spectrum, CPL_spectrum, file_name=output_dir+f"log{log_idx + 1}-",
                                                        CDother=CPL_other, gauge=gauge)
            # If no CPL write only Emission spectrum in text file to compare with experimental data
            else :
                spectrum_text.textfile_emission(xvalues, emission_spectrum, file_name=output_dir+f"log{log_idx + 1}-")   
            
            # Plotting plot_emission spectrum 
            spectrum_plots.plot_emission([emi_energy], [emi_osc], xvalues, emission_spectrum,
                             file_name=output_dir + naming.emission_spectrum_picture(log_idx), spectra=spectra)
            messages.info(f"Emission spectrum done for {log_file}.")
        
        if draw_cpl:
            # plot CPL spectrum 
            spectrum_plots.plot_CPL([emi_energy], [emi_rotat], xvalues, CPL_spectrum,
                             file_name=output_dir + naming.cpl_spectrum_picture(log_idx), spectra=spectra,
                             other=CPL_other if computed_data.derived.optimized_excited_states.CPL_gauges_disagree[log_idx] else None,
                             gauges=_gauge_pair(gauge))
            messages.info(f"CPL spectrum done for {log_file}.") 


def output_optimized_ES_EDD(computed_data: ComputedData, config: Config, images: ImageSettings) -> dict:
    
    """Density difference and dipole pictures of the emitting state of every optimized excited state."""
    drawn = {}
    ref_id = computed_data.metadata.ref_log_file_idx
    output_dir = computed_data.metadata.output_dir
    log_files = computed_data.metadata.log_files
    job_types = computed_data.comp_details.general.job_type
    
    messages.info("")
    
    for log_idx,log_file in enumerate(log_files):
        
        jobs = job_types[log_idx]
        
        if not any("_es" in jb for jb in jobs):
            continue
    
        # Draw the molecule of the log whose orbitals gave the EDD (opt_es log or reference)
        geom_idx = computed_data.derived.optimized_excited_states.orbitals_log_idx[log_idx]
        if geom_idx is None:
            geom_idx = ref_id
        elements_3D_coords = computed_data.results.geometry.elements_3D_coords[geom_idx]
        atom_pairs = computed_data.molecule.connectivity.atom_pairs[geom_idx]
        atoms_Z = computed_data.molecule.atoms_Z[geom_idx]
    
        et_transitions = computed_data.results.excited_states.et_transitions[log_idx]
        emi_state = config_logfile(config, computed_data, log_idx).excited_state_number
        
        # Skip if data is missing
        if (
            et_transitions is None
            or emi_state is None
        ):
            continue
        
        emi_index = emitting_state_index(emi_state, len(et_transitions))
        if emi_index is None:
            continue
    
        et_sym = computed_data.results.excited_states.et_sym[log_idx]
    
        ES_densities = computed_data.derived.optimized_excited_states.ES_densities[log_idx]
        grid_X = computed_data.derived.optimized_excited_states.grid_X[log_idx]
        grid_Y = computed_data.derived.optimized_excited_states.grid_Y[log_idx]
        grid_Z = computed_data.derived.optimized_excited_states.grid_Z[log_idx]
        
        # Skip if data is missing
        if (
            elements_3D_coords is None
            or atom_pairs is None
            or atoms_Z is None
            or et_sym is None
            or ES_densities is None
            or grid_X is None
            or grid_Y is None
            or grid_Z is None
        ):
            continue
        

        # Using ES_densities[0] instead of the index of the transition as ES_densities only contain the transition of index emi_index here.
        # Emission goes from the excited state to the ground state: the electron moves back from
        # the arrival region of the absorption (rho_excited - rho_ground > 0) to its departure
        # region. The density difference is drawn as rho_ground - rho_excited, so that the
        # positive surface is where the electron arrives in the emission, as for the absorption.
        # Why (27/11/2026, Thomas Cauchy): with the sign of the absorption, the pictures had to
        # be read backwards to interpret the emission.
        discretized_EDD_voxels = [-ES_densities[0].edd]
        
        # file img-log<i+1>-emi-EDD-S<n>.png (T<n> for a triplet, <n> for other states), as in the report
        # S1, T1... as in the report: the number of the YAML (excited_state_number) is 1 for S1 and for T1
        messages.info(f"Optimized Excited State EDD visualization in progress for {state_label(et_sym, emi_index)}")
        drawn.update(excited_states.viz_EDD(
            discretized_EDD_voxels,
            grid_X,
            grid_Y,
            grid_Z,
            elements_3D_coords,
            atom_pairs,
            atoms_Z,
            file_names=[output_dir + naming.edd_picture(log_idx, state_label(et_sym, emi_index), emission=True)],
            # the iso-value of edd: that of -edd is the same (|f| and the shares do not change)
            isovalues=[ES_densities[0].edd_isovalue], images=images
        )) 
        
        tdms = computed_data.derived.optimized_excited_states.transition_dipoles[log_idx]
        tdm = tdms[emi_index] if tdms is not None else None
        if tdm is not None:
            # The sign of a transition density is arbitrary: the same picture serves the
            # absorption and the emission (no reversal, unlike the density difference)
            drawn.update(excited_states.viz_transition_density([ES_densities[0].transition_density], grid_X, grid_Y, grid_Z,
                                 elements_3D_coords, atom_pairs, atoms_Z,
                                 file_names=[output_dir + naming.transition_density_picture(
                                     log_idx, state_label(et_sym, emi_index), emission=True)],
                                 vectors=[tdm["dipole"], tdm.get("magnetic")],
                                 isovalues=[ES_densities[0].transition_density_isovalue], images=images))
            excited_states.viz_transition_dipole(elements_3D_coords, atom_pairs, atoms_Z, tdm["dipole"],
                                 tdm["centre"], magnetic=tdm.get("magnetic"),
                                 file_name=output_dir + naming.transition_dipole_picture(
                                     log_idx, state_label(et_sym, emi_index), emission=True),
                                 images=images)
    return drawn




def output_nto_images(computed_data: ComputedData, settings: Settings) -> dict:
    """Pictures of the NTO pairs (hole and electron, colours output.colors.NTO) of the selected states,
    evaluated again one pair at a time on the grid of their pictures (orbitals_on_grid.nto_picture_grid,
    the call that gave their iso-values in data_enrichment, isovalues.nto_isovalues; the grids are
    not kept, why there). Call only when isovalues.nto_pictures_drawn is true.
    """
    drawn = {}
    images = settings.images
    for log_idx, states in enumerate(computed_data.derived.excited_states.nto_pairs):
        # the model of this TD (one per TD since 22/12/2026, Codex review of 0153917..11df907, N4)
        ref = computed_data.derived.excited_states.nto_references[log_idx]
        et_sym = computed_data.results.excited_states.et_sym[log_idx]
        for state in states or []:
            # file img-log<i+1>-NTO-S<n>-pair<p> (T<n> for a triplet), as in the report
            label = naming.state_name(et_sym, state.state - 1)
            for pair_idx, pair in enumerate(state.pairs, 1):
                names = [computed_data.metadata.output_dir + naming.nto_picture(log_idx, label, pair_idx, part)
                         for part in ("hole", "electron")]
                messages.info(f"Generating NTO images: log {log_idx+1}, state {state.state}, pair {pair_idx}")
                # Common grid, every k-th point (smooth images, like the MOs), evaluated directly
                data, x, y, z = orbitals_on_grid.nto_picture_grid(ref, pair, images, settings.nproc)
                drawn.update(wavefunction.viz_MO(data, x, y, z, ref.results.geometry.elements_3D_coords,
                                   ref.molecule.connectivity.atom_pairs, ref.molecule.atoms_Z,
                                   file_names=names, kind="NTO", isovalues=list(pair.isovalues),
                                   reduction=1, images=images))  # already reduced by nto_picture_grid
    return drawn



def output_soc_pictures(computed_data: ComputedData, spectra: SpectrumSettings) -> None:
    """Jablonski-Perrin diagram of every model with spin-orbit couplings (ORCA dosoc), and the
    phosphorescence spectrum of the optimized triplets."""
    output_dir = computed_data.metadata.output_dir
    for log_idx, soc in enumerate(computed_data.results.excited_states.soc):
        if soc and soc["socme"]:
            spectrum_plots.jablonski(soc, file_name=output_dir + naming.jablonski_picture(log_idx))
    for log_idx, phospho in enumerate(computed_data.derived.optimized_excited_states.phosphorescence):
        if phospho:
            spectrum_plots.plot_phosphorescence([s.energy for s in phospho.sublevels],
                               [s.fosc for s in phospho.sublevels],
                               phospho.xvalues, phospho.spectrum,
                               file_name=output_dir + naming.phosphorescence_spectrum_picture(log_idx),
                               spectra=spectra)


def generate_visualization(computed_data: ComputedData, config: Config, compute_flags: ComputeFlags,
                           settings: Settings) -> PictureManifest:
    """Draw all the pictures of the report and return their manifest.

    Every picture file is recorded where it is written (visualization_engine.written), each point of
    view included; then every recorded file is checked on disk, once: a picture announced but missing
    stops the report with its name (pdflatex would fail later, or the report would leave it out
    without a word; until 10/12/2026 the report tested the files itself, at 25 places).

    Parameters
    ----------
    computed_data : ComputedData
    config : Config
    compute_flags : ComputeFlags
        Pictures to draw.
    settings : Settings
        Settings of the report (execution_engine.engine.build_settings): pictures and spectra.

    Returns
    -------
    PictureManifest
        The files written, the iso-value of each iso-surface picture (computed in data_enrichment:
        isovalues.picture_isovalues and nto_isovalues, audit point E1) and the iso-value rules, given to
        generate_report.

    Raises
    ------
    QuchemreportError
        A recorded picture is not on disk.
    """
    with written.recording() as files:
        isovalues = _draw_pictures(computed_data, config, compute_flags, settings)
    output_dir = computed_data.metadata.output_dir
    missing = [name for name in files if not os.path.isfile(os.path.join(output_dir, name))]
    if missing:
        raise QuchemreportError(f"The pictures {', '.join(missing)} were drawn but are not in {output_dir}: "
                                "the report cannot show them (disk full, or the folder changed during the run?).")
    messages.debug(f"{len(files)} picture files written (manifest of the report)")
    return PictureManifest(rules=settings.images.isovalues, files=frozenset(files), isovalues=isovalues)


def _draw_pictures(computed_data: ComputedData, config: Config, compute_flags: ComputeFlags,
                   settings: Settings) -> dict:
    """Draw every picture asked; returns file name -> Isovalue of the iso-surface pictures."""
    isovalues = {}
    messages.info("\n=================================================================")
    messages.info(" Visualization")
    messages.info("=================================================================")

    # Every geometry of the molecule is seen from the side chosen for the reference
    ref_id = computed_data.metadata.ref_log_file_idx
    reference = None
    if ref_id is not None:
        reference = scene_3d.reference_geometry(computed_data.results.geometry.elements_3D_coords[ref_id],
                                                   computed_data.molecule.connectivity.atom_pairs[ref_id],
                                                   computed_data.molecule.atoms_Z[ref_id])
    images = dataclasses.replace(settings.images, reference=reference)
    settings = dataclasses.replace(settings, images=images)
    spectra = settings.spectra

    # Duration of each step at debug, in quchemreport.log (messages.timed, audit point E4, 07/12/2026)

    # Generate molecule representation
    if compute_flags.compute_molecule_representations:
        with messages.timed("the topology pictures"):
            output_molecule_representations(computed_data, images)

    # Ground-state dipole of the reference, beside its topology (option, 06/12/2026)
    if config.output.include.molecule.ground_state_dipole:
        output_ground_state_dipole(computed_data, config.output.dipole_convention, images)
    
    # Generate the outputs for the MO Diagrams
    if compute_flags.compute_MO_diagrams:
        with messages.timed("the MO pictures"):
            isovalues.update(output_MO_diagrams(computed_data, images))
    
    # Generate the outputs for the MEP maps
    if compute_flags.compute_MEP_maps :
        with messages.timed("the MEP pictures"):
            output_MEP_maps(computed_data, images)
    
    # Generate the outputs for the fukui functions
    if compute_flags.compute_fukui_functions :
        with messages.timed("the Fukui pictures"):
            isovalues.update(output_fukui_functions(computed_data, images))
    
    # Generate the output for the Absorption and CD spectrum of the excited states
    do_abso = compute_flags.compute_ES_absorption_spectrum
    do_cd = compute_flags.compute_ES_CD_spectrum
    if (do_abso or do_cd):
        with messages.timed("the absorption and CD spectra"):
            output_ES_absorption_and_CD_spectrum(computed_data, do_cd, do_abso, spectra)
    
    # Generate the outputs for the EDD, OIF and DIP of the excited states
    if compute_flags.draw_ES_EDD_pictures:
        with messages.timed("the EDD and transition density pictures"):
            isovalues.update(output_ES_EDD_and_transition_density(computed_data, images))

    if nto_pictures_drawn(computed_data, compute_flags):
        with messages.timed("the NTO pictures"):
            isovalues.update(output_nto_images(computed_data, settings))
    
    # Generate the output for the Absorption and CD spectrum of the optimized excited states
    do_emi = compute_flags.compute_optimized_ES_emission_spectrum
    do_CPL = compute_flags.compute_optimized_ES_CPL_spectrum
    if (do_emi or do_CPL):
        with messages.timed("the emission and CPL spectra"):
            output_optimized_ES_emission_and_CPL_spectrum(computed_data, config, do_emi, do_CPL, spectra)
    
    # Generate the outputs for the transitions of the optimized excited states
    if compute_flags.draw_optimized_ES_EDD_pictures:
        with messages.timed("the emission EDD pictures"):
            isovalues.update(output_optimized_ES_EDD(computed_data, config, images))

    # Spin-orbit couplings and phosphorescence (ORCA dosoc)
    if compute_flags.compute_ES_transitions_and_EDD or compute_flags.compute_optimized_ES_emission_spectrum:
        output_soc_pictures(computed_data, spectra)
    

    return isovalues
