"""Stack the medium-band photometry of many galaxies into one rest-frame spectrum.

Two methods live here:

* ``stack_2021`` is the method of the original 2021 paper, kept line for line so the
  old result can be reproduced exactly.
* ``spectra_per_unit_mass`` + ``median_stack`` is the corrected method used for the
  results in the README.
"""

from __future__ import annotations

import numpy as np

from .catalog import Catalog
from .cosmology import luminosity_distance_cm

GRID_2021 = np.linspace(250.0, 550.0, 2001)   # nm, the 2021 grid (0.15 nm steps)
GRID = np.arange(250.0, 550.5, 1.0)           # nm, grid for the corrected method

MICROJANSKY_CGS = 1e-29                       # erg / s / cm^2 / Hz


def stack_2021(cat: Catalog, grid: np.ndarray = GRID_2021) -> tuple[np.ndarray, int]:
    """Mean stack exactly as in 2021.

    Galaxies with any non-positive flux are dropped; each remaining galaxy is shifted
    to the rest frame and linearly interpolated onto ``grid`` with ``np.interp``; the
    interpolated fluxes are averaged. ``np.interp`` holds the end values constant
    outside a galaxy's wavelength coverage, which is the flaw the corrected method fixes.
    """
    keep = (cat.flux > 0).all(axis=1)
    total = np.zeros_like(grid)
    for wav, flux, z in zip(cat.wav[keep], cat.flux[keep], cat.z[keep]):
        total += np.interp(grid, wav / (1.0 + z), flux)
    n = int(keep.sum())
    return total / n, n


def rest_frame_coverage(cat: Catalog, grid: np.ndarray) -> np.ndarray:
    """Fraction of galaxies whose rest-frame band coverage includes each grid wavelength."""
    lo = cat.wav.min(axis=1) / (1.0 + cat.z)
    hi = cat.wav.max(axis=1) / (1.0 + cat.z)
    inside = (grid[None, :] >= lo[:, None]) & (grid[None, :] <= hi[:, None])
    return inside.mean(axis=0)


def interp_within_coverage(grid: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Linear interpolation that is NaN outside [min(x), max(x)] instead of flat-extended."""
    order = np.argsort(x)
    x, y = x[order], y[order]
    out = np.interp(grid, x, y)
    out[(grid < x[0]) | (grid > x[-1])] = np.nan
    return out


def luminosity_per_unit_mass(cat: Catalog) -> np.ndarray:
    """Rest-frame L_nu / M* for every band, in erg/s/Hz per solar mass.

    L_nu(rest) = 4 pi D_L^2 f_nu(obs) / (1 + z). Dividing by stellar mass puts galaxies
    of different brightness and distance on one scale, so the stack measures light
    output per unit of stellar mass, which is what a "star formation per unit mass"
    claim needs.
    """
    d_l = luminosity_distance_cm(cat.z)
    l_nu = 4.0 * np.pi * d_l[:, None] ** 2 * cat.flux * MICROJANSKY_CGS / (1.0 + cat.z[:, None])
    return l_nu / 10.0 ** cat.lmass[:, None]


def spectra_per_unit_mass(cat: Catalog, grid: np.ndarray = GRID,
                          min_detections: int = 15) -> np.ndarray:
    """One interpolated rest-frame L_nu/M* spectrum per galaxy, NaN where not covered.

    Only detected bands (error > 0) are used; non-detections and empty bands are
    skipped rather than treated as measurements. Galaxies with fewer than
    ``min_detections`` detected bands are dropped.
    """
    detected = (cat.err > 0) & (cat.flux > 0)
    lum = luminosity_per_unit_mass(cat)
    rows = []
    for i in np.flatnonzero(detected.sum(axis=1) >= min_detections):
        d = detected[i]
        rows.append(interp_within_coverage(grid, cat.wav[i, d] / (1.0 + cat.z[i]), lum[i, d]))
    return np.array(rows) if rows else np.empty((0, grid.size))


def median_stack(spectra: np.ndarray, min_count: int = 25) -> tuple[np.ndarray, np.ndarray]:
    """Median over galaxies at each wavelength, using only galaxies that cover it.

    Returns the stack and the number of contributing galaxies; wavelengths covered by
    fewer than ``min_count`` galaxies are set to NaN.
    """
    count = np.isfinite(spectra).sum(axis=0)
    stack = np.full(spectra.shape[1], np.nan)
    ok = count >= min_count
    if ok.any():
        stack[ok] = np.nanmedian(spectra[:, ok], axis=0)
    return stack, count


def bootstrap(spectra: np.ndarray, statistic, n_boot: int = 500, seed: int = 0) -> np.ndarray:
    """Resample galaxies with replacement and return ``statistic`` for each resample."""
    rng = np.random.default_rng(seed)
    n = spectra.shape[0]
    return np.array([statistic(spectra[rng.integers(0, n, n)]) for _ in range(n_boot)])
