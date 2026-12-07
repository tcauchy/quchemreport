"""Grid computation of the molecular electrostatic potential: nuclear potential minus the
Coulomb potential of the electron density (FFT convolution), with the check of the badly
sampled cores.

Moved from orbitals_on_grid.py, unchanged (step 8 of the review, 04/12/2026).
"""

import numpy as np
from quchemreport.utility_services.parameters import GRID_STEP
from quchemreport.utility_services.log_data import LogData
from quchemreport.data_enrichment import qmckl_backend
from quchemreport.data_enrichment.electron_count import nuclear_charges, valence_electrons


def MEP_on_grid(data_model: LogData, grid_step=GRID_STEP, nproc=4):
    """Electron density and molecular electrostatic potential (MEP) on the grid.

    The MEP is the potential of the nuclei (charges Z minus the ECP core electrons) minus
    the Coulomb potential of the electron density, computed by FFT convolution
    (_coulomb_convolution). The density is renormalized to the number of valence electrons.
    The core density of heavy atoms with an all-electron basis set is too narrow for the
    grid: the cores that the grid samples badly (_badly_sampled_cores) are integrated
    exactly on spheres and treated as point charges added to the nucleus, the density outside
    being renormalized. Checked against Gaussian's cubegen on the 0.002 isodensity surface
    (tests/data/mep_reference): root mean square difference below 0.002 a.u.

    Parameters
    ----------
    data_model : LogData
        Model with the basis set and the MO coefficients.
    grid_step : float, optional
        Step of the grid (bohr).
    nproc : int, optional

    Returns
    -------
    rho : numpy.ndarray
        Density renormalized to the valence electrons (e/bohr^3).
    MEP : numpy.ndarray
        Electrostatic potential (hartree/e).
    X, Y, Z : numpy.ndarray
        Meshgrids of the points (bohr).
    rho_raw : numpy.ndarray
        Density before renormalization (reused by the Fukui functions).
    """

    # With an effective core potential, the density holds only the valence electrons and the
    # nuclei are seen with the charge Z - core electrons (usual approximation, valid outside
    # the core region, i.e. on the iso-density surfaces where the MEP is drawn).
    charges = nuclear_charges(data_model)
    wf = qmckl_backend.Wavefunction(data_model, nproc=nproc)
    X, Y, Z = wf.grid(grid_step)
    geo_spec = wf.geometry
    # Grid axes (regular grid from numpy.mgrid) and exact steps
    axes = [X[:, 0, 0], Y[0, :, 0], Z[0, 0, :]]
    steps = [a[1] - a[0] for a in axes]
    d3r = steps[0]*steps[1]*steps[2]

    rho_raw = wf.density(X, Y, Z)

    # Renormalization of rho to account for discretization errors
    # (expected number of electrons). rho_raw is returned unchanged so that the
    # Fukui functions can reuse it (they are differences of raw densities).
    nb_e = valence_electrons(data_model)
    rho = (nb_e * rho_raw) / (np.sum(rho_raw)*d3r)

    # Cores that the regular grid samples badly (all-electron heavy atoms: about 1.4 of the
    # 28.6 electrons within 0.5 bohr of an iodine nucleus are missed at the default step).
    # Their charge is integrated exactly and seen from outside as a point charge on the
    # nucleus; only the density outside these spheres is renormalized. Without such cores
    # (light atoms, effective core potentials) the potential is computed as before.
    cores = _badly_sampled_cores(wf, axes, rho_raw, d3r)
    rho_e = rho
    if cores:
        rho_e = rho_raw.copy()
        for _, _, box in cores:
            rho_e[box] = 0.0
        rho_e *= (nb_e - sum(q for _, q, _ in cores)) / (np.sum(rho_e)*d3r)
    point_charges = np.array(charges, dtype=float)
    for i, q, _ in cores:
        point_charges[i] -= q

    ## V_n, the contribution from nuclear charges (positive): sum_i Z_i/|r - R_i|,
    ## computed by broadcasting the three grid axes (no full 3D coordinate arrays).
    V_n = np.zeros(rho.shape)
    for i in range(len(geo_spec)):
        R = np.sqrt((axes[0][:, None, None] - geo_spec[i][0])**2
                    + (axes[1][None, :, None] - geo_spec[i][1])**2
                    + (axes[2][None, None, :] - geo_spec[i][2])**2)
        R[R < 0.0005] = np.inf
        V_n += point_charges[i]/R
    del R

    ## V_e, the contribution from the electron density (negative):
    ## V_e(r_k) = d3r * (rho_k + sum_{j != k} rho_j / |r_k - r_j|), i.e. the
    ## convolution of rho with the kernel 1/|d| (0 at d = 0) on the displacements
    ## d = (i*dx, j*dy, l*dz), |i| < n_x... The kernel uses the exact grid steps.
    V_e = rho_e + _coulomb_convolution(rho_e, steps, nproc)
    V_e *= d3r
    MEP = V_n - V_e

    return rho, MEP, X, Y, Z, rho_raw


## Core spheres of the MEP (radii in bohr, at most CORE_NEIGHBOUR_FRACTION x the distance to the
## nearest atom). A core is treated apart when the grid misses more than CORE_CHARGE_TOLERANCE
## electrons within CORE_TEST_RADIUS of the nucleus (steps 0.075-0.1: H, C, N, O < 0.02;
## all-electron Cl 0.09-0.37, Br 0.5-0.7, I 1.4-3.4); its charge is then integrated within
## CORE_RADIUS. Against Gaussian's cubegen potential on the 0.002 surface (RMS, a.u., steps
## 0.075 / 0.1): CH3Cl 0.0031 / 0.013 -> 0.0004 / 0.0008, CH3Br 0.0098 / 0.017 -> 0.0004 /
## 0.0003, CH3I 0.019 / 0.042 -> 0.0006 / 0.0008 (tests/data/mep_reference, test_mep_against_gaussian).
CORE_TEST_RADIUS = 0.5


CORE_RADIUS = 1.0


CORE_NEIGHBOUR_FRACTION = 0.4


CORE_CHARGE_TOLERANCE = 0.05


def _sphere_charge(wf, center, radius, n_radial=60, lebedev_order=35):
    """Electrons within `radius` of `center`: Gauss-Legendre on u with r = radius u^3 (points
    gathered near the nucleus, where the density has its cusp) times a Lebedev sphere."""
    from scipy.integrate import lebedev_rule
    directions, w_ang = lebedev_rule(lebedev_order)          # (3, n), weights summing to 4 pi
    u, w_u = np.polynomial.legendre.leggauss(n_radial)
    u = (u + 1)/2
    r = radius*u**3
    w_r = r**2 * radius*3*u**2 * w_u/2                       # r^2 dr/du du
    points = center[None, None, :] + r[:, None, None]*directions.T[None, :, :]
    rho = wf.density(points[..., 0], points[..., 1], points[..., 2])
    return float(np.sum(rho * w_r[:, None] * w_ang[None, :]))


def _grid_ball(axes, center, radius):
    """(index of the small box around the sphere, boolean mask of the sphere in that box)."""
    ranges = [np.flatnonzero(np.abs(a - c) < radius) for a, c in zip(axes, center)]
    inside = ((axes[0][ranges[0]][:, None, None] - center[0])**2
              + (axes[1][ranges[1]][None, :, None] - center[1])**2
              + (axes[2][ranges[2]][None, None, :] - center[2])**2) < radius**2
    return np.ix_(*ranges), inside


def _badly_sampled_cores(wf, axes, rho_raw, d3r):
    """[(atom index, exact charge within its core sphere, grid mask of the sphere), ...] for
    the atoms whose core density the grid misses by more than CORE_CHARGE_TOLERANCE."""
    geo = np.asarray(wf.geometry, dtype=float)
    distances = np.linalg.norm(geo[:, None] - geo[None], axis=-1) + np.eye(len(geo))*1e9
    limit = CORE_NEIGHBOUR_FRACTION*distances.min(axis=1)
    cores = []
    for i, center in enumerate(geo):
        test_radius = min(CORE_TEST_RADIUS, limit[i])
        box, inside = _grid_ball(axes, center, test_radius)
        on_grid = np.sum(rho_raw[box][inside])*d3r
        if abs(on_grid - _sphere_charge(wf, center, test_radius)) <= CORE_CHARGE_TOLERANCE:
            continue
        radius = min(CORE_RADIUS, limit[i])
        box, inside = _grid_ball(axes, center, radius)
        mask = np.zeros(rho_raw.shape, dtype=bool)
        mask[box] = inside
        cores.append((i, _sphere_charge(wf, center, radius), mask))
    return cores


def _coulomb_convolution(rho, steps, nproc=None):
    """sum_{j != k} rho_j / |r_k - r_j| on a regular grid, by FFT.

    The kernel covers the displacements -(n-1)..(n-1) along each axis. The
    linear convolution is obtained with a circular one of length L >= 2n-1:
    for the output points m = n-1+k (k = 0..n-1) the kernel indices m-j stay in
    [0, 2n-2], so nothing wraps around. This needs (2n)^3 instead of (3n)^3 points."""
    from scipy import fft
    shape = rho.shape
    kernel_shape = [2*n - 1 for n in shape]
    fft_shape = [fft.next_fast_len(k, real=True) for k in kernel_shape]
    disp = [np.arange(1 - n, n) * h for n, h in zip(shape, steps)]
    kernel = (disp[0][:, None, None]**2 + disp[1][None, :, None]**2
              + disp[2][None, None, :]**2)
    kernel[tuple(n - 1 for n in shape)] = np.inf
    np.sqrt(kernel, out=kernel)
    np.divide(1.0, kernel, out=kernel)
    workers = nproc or 1
    spectrum = fft.rfftn(kernel, s=fft_shape, workers=workers)
    del kernel
    spectrum *= fft.rfftn(rho, s=fft_shape, workers=workers)
    full = fft.irfftn(spectrum, s=fft_shape, workers=workers)
    del spectrum
    return np.ascontiguousarray(full[tuple(slice(n - 1, 2*n - 1) for n in shape)])
