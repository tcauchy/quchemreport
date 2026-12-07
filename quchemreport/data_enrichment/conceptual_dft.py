"""Conceptual DFT: Fukui functions and dual descriptor on grids, global indices and condensed
Fukui functions from the energies and charges of the reference and of the ions.

Moved from orbitals_on_grid.py, unchanged (step 8 of the review, 04/12/2026).
"""

import numpy as np
from quchemreport.utility_services.units import EV_PER_HARTREE
from quchemreport.utility_services.parameters import GRID_STEP
from quchemreport.utility_services.log_data import LogData
from quchemreport.data_enrichment import qmckl_backend
from quchemreport.utility_services import messages


def fukui_function(data_model_opt: LogData, data_model_sp: LogData, precomputed_rho_opt=None, label=None, grid_step=GRID_STEP, nproc=4):
    """Fukui function: density difference between the reference and a single point with one
    electron more or less, at the same geometry.

    The difference is taken so that it is the added electron density: rho(N+1) - rho(N)
    when the single point has one more electron (f+), rho(N) - rho(N-1) when it has one
    less (f-).

    Parameters
    ----------
    data_model_opt : LogData
        Reference (N electrons).
    data_model_sp : LogData
        Single point with N+1 or N-1 electrons, at the same geometry.
    precomputed_rho_opt : numpy.ndarray, optional
        Density of the reference on the same grid (from Potential), to avoid computing it
        again.
    label : str, optional
        Unused.
    grid_step : float, optional
    nproc : int, optional

    Returns
    -------
    delta_rho : numpy.ndarray
        Fukui function on the grid.
    X, Y, Z : numpy.ndarray
    rho_opt : numpy.ndarray
        Density of the reference (to reuse for the other single point).

    Raises
    ------
    ValueError
        The two calculations have the same charge.
    """

    wf_opt = qmckl_backend.Wavefunction(data_model_opt, nproc=nproc)
    wf_sp = qmckl_backend.Wavefunction(data_model_sp, nproc=nproc)
    X, Y, Z = wf_opt.grid(grid_step)

    dx, dy, dz = (X[10,0,0] - X[9,0,0]), (Y[0,10,0] - Y[0,9,0]), (Z[0,0,10] - Z[0,0,9])
    d3r = dx*dy*dz

    # Reuse rho_opt only if it is a raw density array on this very grid
    # (anything else, e.g. False after a failed MEP, would silently give f = rho_sp).
    if isinstance(precomputed_rho_opt, np.ndarray) and precomputed_rho_opt.shape == X.shape:
      rho_opt = precomputed_rho_opt
    else:
      if precomputed_rho_opt is not None:
        messages.warning("precomputed reference density ignored (not an array on the Fukui grid)")
      rho_opt = wf_opt.density(X, Y, Z)
    
    rho_sp = wf_sp.density(X, Y, Z)
    
    charge_diff = data_model_opt.molecule.charge - data_model_sp.molecule.charge
    messages.debug("OPT and SP charges and diff", data_model_opt.molecule.charge , data_model_sp.molecule.charge, charge_diff )
    ## Calculation of the delta rho  
    ## For f+ we should have density of anion - density of ground state (charge_diff = 0 --1)
    ## For f- we should have density of ground state - density of cation (charge_diff = 0 -+1)   
    if charge_diff > 0 :
        delta_rho = np.subtract(rho_sp, rho_opt)
    elif  charge_diff < 0 :
        delta_rho = np.subtract(rho_opt, rho_sp)


    else:
        raise ValueError("Fukui function requested for two calculations with the same charge")

    messages.debug("Rho : ", np.sum(rho_opt)*d3r, "(", np.min(rho_opt)," ... ", np.max(rho_opt),")")
    messages.debug("d : ", dx, dy, dz)
    messages.debug("P0 : ", X[0,0,0], Y[0,0,0], Z[0,0,0])
    messages.debug("P1 : ", X[-1,0,0], Y[0,-1,0], Z[0,0,-1])

    return delta_rho, X, Y, Z, rho_opt


def dual_descriptor(data_model_opt: LogData, delta_rho_plus, delta_rho_minus, grid_step=GRID_STEP):

    """Dual descriptor f+ - f- on the grid of the reference.

    Parameters
    ----------
    data_model_opt : LogData
        Reference (for the grid).
    delta_rho_plus, delta_rho_minus : numpy.ndarray
        Fukui functions f+ and f- (Fukui).
    grid_step : float, optional

    Returns
    -------
    dual : numpy.ndarray
    X, Y, Z : numpy.ndarray
    """
    X, Y, Z = qmckl_backend.Wavefunction(data_model_opt).grid(grid_step)

    #delta_rho_plus = np.subtract(rho_spplus, rho_opt)
    #delta_rho_minus = np.subtract(rho_opt, rho_spminus)
    delta_rho_2 =  np.subtract(delta_rho_plus, delta_rho_minus)


    return delta_rho_2, X, Y, Z


def CDFT_plus_indices(data_model_opt: LogData, data_model_spplus: LogData):
    """Electron affinity and condensed f+ from the single point with one more electron.

    Parameters
    ----------
    data_model_opt : LogData
        Reference (N electrons).
    data_model_spplus : LogData
        Single point with N+1 electrons.

    Returns
    -------
    A : float or None
        Electron affinity E(N) - E(N+1), in eV.
    fplus_mulliken, fplus_hirshfeld : numpy.ndarray or None
        Condensed f+ per atom: charge(N) - charge(N+1) (Hirshfeld: empty unless both logs have them).
        All None when the energies or the Mulliken charges are missing.
    """
    Eref = data_model_opt.results.wavefunction.total_molecular_energy
    Eplus = data_model_spplus.results.wavefunction.total_molecular_energy
    Mulliken_partial_charges_opt = data_model_opt.results.wavefunction.Mulliken_partial_charges
    Mulliken_partial_charges_spplus = data_model_spplus.results.wavefunction.Mulliken_partial_charges
    Hirshfeld_partial_charges_opt = data_model_opt.results.wavefunction.Hirshfeld_partial_charges
    Hirshfeld_partial_charges_spplus = data_model_spplus.results.wavefunction.Hirshfeld_partial_charges

    # Check if all necessary data is available
    if (
      Eref is None
      or Eplus is None
      or Mulliken_partial_charges_opt is None
      or Mulliken_partial_charges_spplus is None
    ):
      return None, None, None

    # total_molecular_energy is in hartree (scanlog converts the cclib eV values); A in eV
    A = (Eref-Eplus) * EV_PER_HARTREE

    OPT_charges = np.array(Mulliken_partial_charges_opt)
    SPplus_charges = np.array(Mulliken_partial_charges_spplus)
    condensed_fplus_mulliken = np.subtract(OPT_charges, SPplus_charges)

    # A condensed Fukui function is a difference of the charges of two logs: with Hirshfeld
    # charges in only one of them (pop=hirshfeld forgotten in the ion single point) it cannot be
    # computed and is left empty, as when no log prints them. Before 28/11/2026 the empty list
    # was subtracted from the array and the report stopped (review finding 1.4).
    if Hirshfeld_partial_charges_opt is not None and Hirshfeld_partial_charges_spplus is not None:
      condensed_fplus_hirshfeld = np.subtract(np.array(Hirshfeld_partial_charges_opt),
                                           np.array(Hirshfeld_partial_charges_spplus))
    else:
      condensed_fplus_hirshfeld = np.array([])

    return A, condensed_fplus_mulliken, condensed_fplus_hirshfeld


    #return A, condensed_fplus_mulliken


def CDFT_minus_indices(data_model_opt: LogData, data_model_spminus: LogData):
    """Ionization potential and condensed f- from the single point with one electron less.

    Parameters
    ----------
    data_model_opt : LogData
        Reference (N electrons).
    data_model_spminus : LogData
        Single point with N-1 electrons.

    Returns
    -------
    I : float or None
        Ionization potential E(N-1) - E(N), in eV.
    fminus_mulliken, fminus_hirshfeld : numpy.ndarray or None
        Condensed f- per atom: charge(N-1) - charge(N) (Hirshfeld: empty unless both logs have them).
    """
    Eref = data_model_opt.results.wavefunction.total_molecular_energy
    Eminus = data_model_spminus.results.wavefunction.total_molecular_energy
    Mulliken_partial_charges_opt = data_model_opt.results.wavefunction.Mulliken_partial_charges
    Mulliken_partial_charges_spminus = data_model_spminus.results.wavefunction.Mulliken_partial_charges
    Hirshfeld_partial_charges_opt = data_model_opt.results.wavefunction.Hirshfeld_partial_charges
    Hirshfeld_partial_charges_spminus = data_model_spminus.results.wavefunction.Hirshfeld_partial_charges
    
    # Skip if missing data
    if (
      Eref is None
      or Eminus is None
      or Mulliken_partial_charges_opt is None
      or Mulliken_partial_charges_spminus is None
    ):
      return None, None, None

    # total_molecular_energy is in hartree (scanlog converts the cclib eV values); I in eV
    I = (Eminus-Eref) * EV_PER_HARTREE

    OPT_charges = np.array(Mulliken_partial_charges_opt)
    SPminus_charges = np.array(Mulliken_partial_charges_spminus)
    condensed_fminus_mulliken = np.subtract(SPminus_charges, OPT_charges)

    # Both logs needed, as for f+ in CDFT_plus_indices
    if Hirshfeld_partial_charges_opt is not None and Hirshfeld_partial_charges_spminus is not None:
      condensed_fminus_hirshfeld = np.subtract(np.array(Hirshfeld_partial_charges_spminus),
                                            np.array(Hirshfeld_partial_charges_opt))
    else:
      condensed_fminus_hirshfeld = np.array([])

    return I, condensed_fminus_mulliken, condensed_fminus_hirshfeld


    #return I, condensed_fminus_mulliken

def CDFT_indices(data_model_opt: LogData, data_model_spplus: LogData, data_model_spminus: LogData):

    """Conceptual DFT global indices and condensed Fukui functions (finite differences).

    A and I come from the single points with one more and one less electron; when both
    exist: electronegativity Chi = (I + A)/2, hardness Eta = I - A, electrophilicity
    Omega = Chi^2 / (2 Eta) (A, I, Chi, Eta, Omega in eV), electron flow DeltaN = Chi / Eta (a
    number of electrons, no unit; "(eV)" here until 07/12/2026 read as its unit), and the
    condensed dual descriptor f+ - f-.

    Parameters
    ----------
    data_model_opt : LogData or None
        Reference.
    data_model_spplus, data_model_spminus : LogData or None
        Single points with N+1 and N-1 electrons.

    Returns
    -------
    tuple
        A, I, Chi, Eta, Omega, DeltaN, then the condensed f+, f-, dual descriptor with
        Mulliken charges, then with Hirshfeld charges; None for what cannot be computed.
    """

    if data_model_opt is None:
      return None, None, None, None, None, None, None, None, None, None, None, None

    # Compute the CDFT Plus Indices
    A = None
    condensed_fplus_mulliken = None
    condensed_fplus_hirshfeld = None
    if data_model_spplus is not None:
      A, condensed_fplus_mulliken, condensed_fplus_hirshfeld = CDFT_plus_indices(data_model_opt, data_model_spplus)
    
    # Compute the CDFT Minus Indices
    I = None
    condensed_fminus_mulliken = None
    condensed_fminus_hirshfeld = None
    if data_model_spminus is not None:
      I, condensed_fminus_mulliken, condensed_fminus_hirshfeld = CDFT_minus_indices(data_model_opt, data_model_spminus)
    
    
    #A, condensed_fplus_mulliken = CDFT_plus_indices(j_data_opt, j_data_spplus)
    #I, condensed_fminus_mulliken = CDFT_minus_indices(j_data_opt, j_data_spminus)


    has_dual = (
      # CDFT Plus Indices available
      (
        A is not None
        and condensed_fplus_mulliken is not None
        and condensed_fplus_hirshfeld is not None
      )
      # CDFT Minus Indices available
      and (
        I is not None
        and condensed_fminus_mulliken is not None
        and condensed_fminus_hirshfeld is not None
      )
    )
    
    Chi = None
    Eta = None
    Omega = None
    DeltaN = None
    condensed_dual_mulliken = None
    condensed_dual_hirshfeld = None
    
    if has_dual:
      Chi = (I+A)/2.
      Eta = I-A
      Omega = Chi*Chi/(2*Eta)
      DeltaN = Chi/Eta

      ## Calculations for the condensed fukui and condensed dual descriptor based on Mulliken and Hirshfeld charges 
      condensed_dual_mulliken = np.subtract(condensed_fplus_mulliken, condensed_fminus_mulliken)
      # f+ - f-: empty when one of them could not be computed (Hirshfeld charges missing in a log)
      if len(condensed_fplus_hirshfeld) and len(condensed_fminus_hirshfeld):
        condensed_dual_hirshfeld = np.subtract(condensed_fplus_hirshfeld, condensed_fminus_hirshfeld)
      else:
        condensed_dual_hirshfeld = np.array([])

    #c_Omega_plus_mulliken = np.multiply(Omega, condensed_fplus_mulliken)
    #c_Omega_minus_mulliken = np.multiply(Omega, condensed_fminus_mulliken)
    #c_Omega_dual_mulliken = np.multiply(Omega, condensed_dual_mulliken)

    #c_Omega_plus_hirshfeld = np.multiply(Omega, condensed_fplus_hirshfeld)
    #c_Omega_minus_hirshfeld = np.multiply(Omega, condensed_fminus_hirshfeld)
    #c_Omega_dual_hirshfeld = np.multiply(Omega, condensed_dual_hirshfeld)

    #return A, I, Chi, Eta, Omega, DeltaN, condensed_fplus_mulliken, condensed_fminus_mulliken, condensed_dual_mulliken, condensed_fplus_hirshfeld, condensed_fminus_hirshfeld, condensed_dual_hirshfeld, c_Omega_plus_mulliken, c_Omega_minus_mulliken, c_Omega_dual_mulliken, c_Omega_plus_hirshfeld, c_Omega_minus_hirshfeld, c_Omega_dual_hirshfeld

    return A, I, Chi, Eta, Omega, DeltaN, condensed_fplus_mulliken, condensed_fminus_mulliken, condensed_dual_mulliken, condensed_fplus_hirshfeld, condensed_fminus_hirshfeld, condensed_dual_hirshfeld
