"""Conceptual DFT: Fukui functions and dual descriptor on grids, global indices and condensed
Fukui functions from the energies and charges of the ions and of their N-electron system (the
reference, or the neutral molecule in the medium of the ion: reactivity.n_electron_system).

Moved from orbitals_on_grid.py, unchanged (step 8 of the review, 04/12/2026).
"""

from typing import Optional

import numpy as np
from quchemreport.utility_services.units import EV_PER_HARTREE
from quchemreport.utility_services.parameters import GRID_STEP
from quchemreport.utility_services.log_data import LogData
from quchemreport.utility_services.computed_data import CDFTIndices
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

    References
    ----------
    .. [1] R. G. Parr, W. Yang, J. Am. Chem. Soc. 1984, 106, 4049, doi:10.1021/ja00326a036, eq. 5
       (f+ as the derivative from the right; f- from the left), here by finite differences.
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

    References
    ----------
    .. [1] C. Morell, A. Grand, A. Toro-Labbe, J. Phys. Chem. A 2005, 109, 205, doi:10.1021/jp046577a,
       eq. 19 (Delta f = f+ - f-, > 0 on electrophilic sites; checked 08/12/2026).
    .. [2] V. Tognetti et al., Phys. Chem. Chem. Phys. 2013, 15, 14465, doi:10.1039/c3cp51169c (a known
       limit: where frontier-orbital theory fails, e.g. nitrobenzene, isoquinoline).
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
        Condensed f+ per atom: charge(N) - charge(N+1) (Hirshfeld: empty unless both logs have them);
        None without the Mulliken charges of both logs. All None without the two energies.

    References
    ----------
    .. [1] W. Yang, W. J. Mortier, J. Am. Chem. Soc. 1986, 108, 5708, doi:10.1021/ja00279a008 (condensed
       Fukui functions from the populations of the N-1, N, N+1 systems; checked 08/12/2026).
    """
    Eref = data_model_opt.results.wavefunction.total_molecular_energy
    Eplus = data_model_spplus.results.wavefunction.total_molecular_energy
    Mulliken_partial_charges_opt = data_model_opt.results.wavefunction.Mulliken_partial_charges
    Mulliken_partial_charges_spplus = data_model_spplus.results.wavefunction.Mulliken_partial_charges
    Hirshfeld_partial_charges_opt = data_model_opt.results.wavefunction.Hirshfeld_partial_charges
    Hirshfeld_partial_charges_spplus = data_model_spplus.results.wavefunction.Hirshfeld_partial_charges

    # The electron affinity needs the two energies only; the condensed Fukui function also needs
    # the Mulliken charges of both logs (until 08/12/2026 a missing charge left out the A too,
    # audit point A4 c)
    if Eref is None or Eplus is None:
      return None, None, None
    if Mulliken_partial_charges_opt is None or Mulliken_partial_charges_spplus is None:
      return (Eref-Eplus) * EV_PER_HARTREE, None, None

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
        Condensed f- per atom: charge(N-1) - charge(N) (Hirshfeld: empty unless both logs have them);
        None without the Mulliken charges of both logs. All None without the two energies.

    References
    ----------
    .. [1] W. Yang, W. J. Mortier, J. Am. Chem. Soc. 1986, 108, 5708, doi:10.1021/ja00279a008 (condensed
       Fukui functions from the populations of the N-1, N, N+1 systems; checked 08/12/2026).
    """
    Eref = data_model_opt.results.wavefunction.total_molecular_energy
    Eminus = data_model_spminus.results.wavefunction.total_molecular_energy
    Mulliken_partial_charges_opt = data_model_opt.results.wavefunction.Mulliken_partial_charges
    Mulliken_partial_charges_spminus = data_model_spminus.results.wavefunction.Mulliken_partial_charges
    Hirshfeld_partial_charges_opt = data_model_opt.results.wavefunction.Hirshfeld_partial_charges
    Hirshfeld_partial_charges_spminus = data_model_spminus.results.wavefunction.Hirshfeld_partial_charges
    
    # The ionization potential needs the two energies only; the condensed Fukui function also needs
    # the Mulliken charges of both logs (until 08/12/2026 a missing charge left out the I too,
    # audit point A4 c)
    if Eref is None or Eminus is None:
      return None, None, None
    if Mulliken_partial_charges_opt is None or Mulliken_partial_charges_spminus is None:
      return (Eminus-Eref) * EV_PER_HARTREE, None, None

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

def CDFT_indices(data_model_opt: LogData, data_model_spplus: LogData, data_model_spminus: LogData,
                 neutral_plus: Optional[LogData] = None, neutral_minus: Optional[LogData] = None):

    """Conceptual DFT global indices and condensed Fukui functions (finite differences).

    A and I come from the energies of the single points with one more and one less electron; when
    both exist (charges not needed): electronegativity Chi = (I + A)/2, hardness Eta = I - A (Parr,
    Szentpaly, Liu 1999; half of it in Parr and Pearson 1983), electrophilicity
    Omega = Chi^2 / (2 Eta) (A, I, Chi, Eta, Omega in eV), electron flow DeltaN = Chi / Eta (a
    number of electrons, no unit; "(eV)" here until 07/12/2026 read as its unit), and the
    condensed dual descriptor f+ - f-.

    Parameters
    ----------
    data_model_opt : LogData or None
        Reference.
    data_model_spplus, data_model_spminus : LogData or None
        Single points with N+1 and N-1 electrons.
    neutral_plus, neutral_minus : LogData or None
        N-electron system of each single point, in its medium (reactivity.n_electron_system, 20/12/2026); the reference
        when None.

    Returns
    -------
    CDFTIndices
        A, I, chi, eta, omega, delta_n, then the condensed f+, f-, dual descriptor with
        Mulliken charges, then with Hirshfeld charges; None for what cannot be computed (a tuple
        of 12 values in this order until 08/12/2026).

    References
    ----------
    .. [1] R. G. Parr, L. v. Szentpaly, S. Liu, J. Am. Chem. Soc. 1999, 121, 1922, doi:10.1021/ja983494x,
       eqs. 3, 5, 6, 7 (Eta = I - A, Omega, DeltaN_max; checked 08/12/2026).
    .. [2] R. G. Parr, R. G. Pearson, J. Am. Chem. Soc. 1983, 105, 7512, doi:10.1021/ja00364a005, eq. 5
       (Eta = (I - A)/2: the other convention).
    .. [3] P. K. Chattaraj, U. Sarkar, D. R. Roy, Chem. Rev. 2006, 106, 2065, doi:10.1021/cr040109f, eq. 6
       (Eta = I - A in the electrophilicity literature).
    """

    if data_model_opt is None:
      return CDFTIndices()

    # Compute the CDFT Plus Indices
    A = None
    condensed_fplus_mulliken = None
    condensed_fplus_hirshfeld = None
    if data_model_spplus is not None:
      A, condensed_fplus_mulliken, condensed_fplus_hirshfeld = CDFT_plus_indices(neutral_plus or data_model_opt,
                                                                                 data_model_spplus)
    
    # Compute the CDFT Minus Indices
    I = None
    condensed_fminus_mulliken = None
    condensed_fminus_hirshfeld = None
    if data_model_spminus is not None:
      I, condensed_fminus_mulliken, condensed_fminus_hirshfeld = CDFT_minus_indices(neutral_minus or data_model_opt,
                                                                                    data_model_spminus)
    
    
    #A, condensed_fplus_mulliken = CDFT_plus_indices(j_data_opt, j_data_spplus)
    #I, condensed_fminus_mulliken = CDFT_minus_indices(j_data_opt, j_data_spminus)


    # Global indices from A and I alone (energies), the condensed dual descriptor from the charges
    # of the three logs. Until 08/12/2026 the global indices also waited for the charges (audit
    # point A4 c, Thomas Cauchy's decision): they need only the energies (Parr, Szentpaly, Liu,
    # J. Am. Chem. Soc. 1999, 121, 1922, doi:10.1021/ja983494x, eqs. 3, 5, 6).
    has_global = A is not None and I is not None
    has_dual = (
      has_global
      and condensed_fplus_mulliken is not None and condensed_fplus_hirshfeld is not None
      and condensed_fminus_mulliken is not None and condensed_fminus_hirshfeld is not None
    )
    if A is not None and A < 0:
      messages.warning(f"electron affinity A = {A:.3f} eV < 0: the anion (one more electron) is higher in "
                       "energy than the reference at this level of theory (an unbound anion, or a basis set "
                       "without diffuse functions); the electronegativity, hardness, electrophilicity and "
                       "electron flow built on A are to be read with that in mind.")
    
    Chi = None
    Eta = None
    Omega = None
    DeltaN = None
    condensed_dual_mulliken = None
    condensed_dual_hirshfeld = None
    
    if has_global:
      # Convention of Parr, Szentpaly, Liu 1999 (eq. 6, ground-state parabola): Eta = I - A, without
      # the 1/2 of Parr and Pearson 1983 (eq. 5); Omega = Chi^2 / 2 Eta (eq. 3), DeltaN = Chi / Eta (eq. 5)
      Chi = (I+A)/2.
      Eta = I-A
      Omega = Chi*Chi/(2*Eta)
      DeltaN = Chi/Eta
    if has_dual:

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

    return CDFTIndices(A, I, Chi, Eta, Omega, DeltaN, condensed_fplus_mulliken, condensed_fminus_mulliken,
                       condensed_dual_mulliken, condensed_fplus_hirshfeld, condensed_fminus_hirshfeld,
                       condensed_dual_hirshfeld)
