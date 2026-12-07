"""Emission-line strength measured from a stacked spectrum.

At the medium-band resolution (~8-11 nm in the rest frame at z ~ 1) a line shows up
as a broad bump. Its equivalent width is the area of that bump relative to the
continuum: EW = integral of (S / C - 1) over the line window, where C is a straight
line fitted to the stack in two windows either side. Interpolating between bands
spreads the line out but keeps its area, so this recovers the rest-frame EW
(checked on synthetic galaxies in tests/).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Line:
    name: str
    center: float                    # nm, rest frame
    window: tuple[float, float]      # nm, integrated
    blue: tuple[float, float]        # nm, continuum
    red: tuple[float, float]         # nm, continuum


# [O III] 4959, 5007 and H-beta 4861 blend at this resolution, so they are measured together.
# [O II] 3727 is not measured: at this resolution it sits on the Balmer break (364.6 nm),
# and no straight-line continuum separates the two (see README, Limitations).
O3HB = Line("[O III]+Hb", 500.7, window=(478.0, 516.0), blue=(455.0, 474.0), red=(520.0, 545.0))


def _in(grid: np.ndarray, span: tuple[float, float]) -> np.ndarray:
    return (grid >= span[0]) & (grid <= span[1])


def equivalent_width(grid: np.ndarray, spectrum: np.ndarray, line: Line) -> float:
    """Rest-frame equivalent width in angstroms (positive = emission). NaN if not covered."""
    cont = (_in(grid, line.blue) | _in(grid, line.red)) & np.isfinite(spectrum)
    win = _in(grid, line.window)
    if cont.sum() < 4 or not np.isfinite(spectrum[win]).all():
        return np.nan
    slope, intercept = np.polyfit(grid[cont], spectrum[cont], 1)
    continuum = slope * grid[win] + intercept
    excess = spectrum[win] / continuum - 1.0
    return float(np.trapezoid(excess, grid[win]) * 10.0)   # nm -> angstrom
