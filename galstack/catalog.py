"""Load and join the CANDELS/SHARDS GOODS-N catalogues of Barro et al. (2019).

Two public tables are used:

* the FAST stellar-population catalogue (redshift, log stellar mass, log specific SFR), and
* the SHARDS photometry catalogue (25 medium bands from 500 to 941 nm: effective
  wavelength, flux and flux error for every galaxy).

Both are whitespace-separated text with a one-line header, so numpy is enough to read
them. Fluxes are kept in the catalogue's units (microjansky).
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path

import numpy as np

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
MASS_FILE = "hlsp_candels_hst_wfc3_goodsn-barro19_multi_v1_mass-fast-cat.txt.gz"
PHOT_FILE = "hlsp_candels_hst_wfc3_goodsn-barro19_multi_v1_photometry-shards-cat.txt.gz"


@dataclass
class Catalog:
    """One row per galaxy; the photometry arrays have one column per SHARDS band."""

    ids: np.ndarray      # (N,)  CANDELS ID
    z: np.ndarray        # (N,)  redshift
    lmass: np.ndarray    # (N,)  log10 stellar mass / Msun (FAST)
    lssfr: np.ndarray    # (N,)  log10 specific SFR / yr^-1 (FAST)
    wav: np.ndarray      # (N, 25) observed effective wavelength, nm
    flux: np.ndarray     # (N, 25) flux density, microjansky
    err: np.ndarray      # (N, 25) flux error; 0 marks a non-detection
    bands: list[str]

    def __len__(self) -> int:
        return len(self.ids)

    def subset(self, mask: np.ndarray) -> "Catalog":
        return Catalog(
            self.ids[mask], self.z[mask], self.lmass[mask], self.lssfr[mask],
            self.wav[mask], self.flux[mask], self.err[mask], self.bands,
        )


def _read_table(path: Path) -> tuple[list[str], np.ndarray]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        header = fh.readline().lstrip("#").split()
    data = np.loadtxt(path, skiprows=1)
    if data.shape[1] != len(header):
        raise ValueError(f"{path.name}: {len(header)} header names but {data.shape[1]} columns")
    return header, data


def load_catalog(data_dir: Path | str = DATA_DIR) -> Catalog:
    """Read both catalogues and join them on galaxy ID (rows in mass-catalogue order)."""
    data_dir = Path(data_dir)
    mass_cols, mass = _read_table(data_dir / MASS_FILE)
    phot_cols, phot = _read_table(data_dir / PHOT_FILE)
    m = {name: mass[:, i] for i, name in enumerate(mass_cols)}

    mass_ids = m["ID"].astype(int)
    phot_ids = phot[:, phot_cols.index("ID")].astype(int)
    # The photometry file is sorted by ID as text (1, 10, 100, ...), the mass file numerically.
    order = np.argsort(phot_ids)
    rows = order[np.searchsorted(phot_ids[order], mass_ids)]
    if not np.array_equal(phot_ids[rows], mass_ids):
        raise ValueError("galaxy IDs in the two catalogues do not match")
    phot = phot[rows]

    def cols(prefix: str) -> list[int]:
        return [i for i, name in enumerate(phot_cols) if name.startswith(prefix)]

    flux_idx = [i for i in cols("Flux_") if not phot_cols[i].startswith("Flux_err")]
    bands = [phot_cols[i].removeprefix("Flux_") for i in flux_idx]
    return Catalog(
        ids=mass_ids,
        z=m["z"],
        lmass=m["lmass"],
        lssfr=m["lssfr"],
        wav=phot[:, cols("Eff_wav_")],
        flux=phot[:, flux_idx],
        err=phot[:, cols("Flux_err_")],
        bands=bands,
    )


def select(cat: Catalog, mass_lo: float, mass_hi: float,
           z_lo: float = 0.5, z_hi: float = 1.5) -> Catalog:
    """Galaxies with mass_lo <= log M* < mass_hi and z_lo <= z < z_hi (the 2021 cuts)."""
    mask = (cat.lmass >= mass_lo) & (cat.lmass < mass_hi) & (cat.z >= z_lo) & (cat.z < z_hi)
    return cat.subset(mask)
