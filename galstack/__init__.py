"""Stacked rest-frame spectra of z ~ 1 galaxies from CANDELS/SHARDS medium-band photometry."""

from .catalog import Catalog, load_catalog, select
from .lines import O3HB, Line, equivalent_width
from .stacking import (
    GRID,
    GRID_2021,
    bootstrap,
    median_stack,
    rest_frame_coverage,
    spectra_per_unit_mass,
    stack_2021,
)

MASS_BINS = ((7, 8), (8, 9), (9, 10), (10, 11))

__all__ = [
    "Catalog", "load_catalog", "select", "Line", "O3HB", "equivalent_width", "GRID",
    "GRID_2021", "bootstrap", "median_stack", "rest_frame_coverage", "spectra_per_unit_mass",
    "stack_2021", "MASS_BINS",
]
