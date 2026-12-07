import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from galstack import (  # noqa: E402
    GRID, MASS_BINS, O3HB, equivalent_width, load_catalog, median_stack, select, stack_2021,
)
from galstack.cosmology import luminosity_distance_mpc  # noqa: E402
from galstack.stacking import interp_within_coverage  # noqa: E402


@pytest.fixture(scope="module")
def catalog():
    return load_catalog()


def test_catalogue_join(catalog):
    assert len(catalog) == 35_445
    assert catalog.flux.shape == (35_445, 25)
    assert catalog.bands[0] == "f500w17" and catalog.bands[-1] == "f941w33"


# Sample sizes and the first/last values of each stack, as printed by the 2021 notebook.
EXPECTED_2021 = {
    (7, 8): (579, 0.07332623, 0.15843473),
    (8, 9): (2812, 0.18604933, 0.46508280),
    (9, 10): (1794, 0.64056065, 2.05767237),
    (10, 11): (695, 1.09794334, 9.11835233),
}


@pytest.mark.parametrize("mass_bin", MASS_BINS)
def test_reproduces_2021_result_exactly(catalog, mass_bin):
    stack, n = stack_2021(select(catalog, *mass_bin))
    n_exp, first, last = EXPECTED_2021[mass_bin]
    assert n == n_exp
    assert stack[0] == pytest.approx(first, abs=1e-8)
    assert stack[-1] == pytest.approx(last, abs=1e-8)


def test_luminosity_distance():
    # Flat LCDM, H0 = 70, Omega_m = 0.3: D_L(z = 1) = 6607.7 Mpc; D_L ~ cz/H0 at small z.
    assert luminosity_distance_mpc(np.array([1.0]))[0] == pytest.approx(6607.7, abs=0.5)
    assert luminosity_distance_mpc(np.array([0.001]))[0] == pytest.approx(4.284, rel=1e-3)


def test_no_extrapolation_outside_coverage():
    grid = np.linspace(0, 10, 11)
    out = interp_within_coverage(grid, np.array([6.0, 2.0, 4.0]), np.array([3.0, 1.0, 2.0]))
    assert np.isnan(out[:2]).all() and np.isnan(out[7:]).all()
    assert np.allclose(out[2:7], [1.0, 1.5, 2.0, 2.5, 3.0])   # input order does not matter


def test_median_uses_only_galaxies_that_cover_each_wavelength():
    spectra = np.array([[1.0, 1.0, np.nan], [3.0, 3.0, 5.0], [2.0, np.nan, np.nan]])
    stack, count = median_stack(spectra, min_count=2)
    assert count.tolist() == [3, 2, 1]
    assert stack[0] == 2.0 and stack[1] == 2.0 and np.isnan(stack[2])


def test_equivalent_width_recovers_a_known_line():
    """End to end on fake galaxies: put a 50 A line in a flat spectrum, observe it through
    25 contiguous 17 nm top-hat bands at random redshifts, stack, and measure it back."""
    rng = np.random.default_rng(1)
    ew_true_nm, centre_nm, sigma_nm = 5.0, O3HB.center, 0.2
    band_centres = 500.0 + 17.0 * np.arange(25)
    fine = np.linspace(480.0, 940.0, 46_001)
    spectra = []
    for z in rng.uniform(0.5, 0.85, 400):
        rest = fine / (1 + z)
        f_nu = 1 + ew_true_nm / (sigma_nm * np.sqrt(2 * np.pi)) * np.exp(
            -0.5 * ((rest - centre_nm) / sigma_nm) ** 2)
        band_flux = [f_nu[np.abs(fine - c) <= 8.5].mean() for c in band_centres]
        spectra.append(interp_within_coverage(GRID, band_centres / (1 + z), np.array(band_flux)))
    stack, _ = median_stack(np.array(spectra))
    assert equivalent_width(GRID, stack, O3HB) == pytest.approx(10 * ew_true_nm, rel=0.10)
