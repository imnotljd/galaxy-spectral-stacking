"""Luminosity distance in a flat Lambda-CDM universe (H0 = 70 km/s/Mpc, Omega_m = 0.3)."""

from __future__ import annotations

import numpy as np

C_KM_S = 299_792.458
MPC_CM = 3.085_677_581e24


def luminosity_distance_mpc(z, h0: float = 70.0, omega_m: float = 0.3) -> np.ndarray:
    """D_L(z) = (1 + z) * (c / H0) * integral_0^z dz' / E(z'), with E(z) = sqrt(Om (1+z)^3 + 1 - Om)."""
    z = np.asarray(z, dtype=float)
    grid = np.linspace(0.0, max(float(z.max(initial=0.0)), 1e-6), 20_001)
    inv_e = 1.0 / np.sqrt(omega_m * (1.0 + grid) ** 3 + (1.0 - omega_m))
    comoving = np.concatenate([[0.0], np.cumsum(0.5 * (inv_e[1:] + inv_e[:-1]) * np.diff(grid))])
    return (1.0 + z) * (C_KM_S / h0) * np.interp(z, grid, comoving)


def luminosity_distance_cm(z, **kwargs) -> np.ndarray:
    return luminosity_distance_mpc(z, **kwargs) * MPC_CM
