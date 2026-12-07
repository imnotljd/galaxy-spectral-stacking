"""Reproduce the 2021 result, then redo it with the corrected method.

Writes figures/ and results/ and prints a summary table. Takes about a minute.
Run from the repository root:  python scripts/run_analysis.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from galstack import (  # noqa: E402
    GRID, GRID_2021, MASS_BINS, O3HB, bootstrap, equivalent_width, load_catalog,
    median_stack, rest_frame_coverage, select, spectra_per_unit_mass, stack_2021,
)

FIG, RES = ROOT / "figures", ROOT / "results"
MIN_DETECTIONS = 15
N_BOOT = 500
UV_WINDOW = (270.0, 290.0)     # nm, near-UV continuum, light from young stars

# Ordinal blue ramp, light (low mass) to dark (high mass); validated for a white surface.
COLOURS = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]
INK, INK2, GRIDC, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": AXIS,
    "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": GRIDC, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
})


def label(lo: int, hi: int) -> str:
    return rf"$10^{{{lo}}}$–$10^{{{hi}}}\,M_\odot$"


def uv_level(grid: np.ndarray, stack: np.ndarray) -> float:
    win = (grid >= UV_WINDOW[0]) & (grid <= UV_WINDOW[1])
    return float(np.mean(stack[win]))


def mark_features(ax, y_text):
    for x, name in [(372.7, "[O II]"), (400.0, "4000 Å\nbreak"), (500.7, "[O III]+Hβ")]:
        ax.axvline(x, color=INK2, lw=0.8, ls=(0, (3, 3)), zorder=0)
        ax.text(x + 2, y_text, name, color=INK2, fontsize=8.5, va="top")


def main() -> None:
    FIG.mkdir(exist_ok=True)
    RES.mkdir(exist_ok=True)
    cat = load_catalog()

    rows, stacks, sensitivity = [], {}, []
    old_stacks, old_cov = {}, {}
    for lo, hi in MASS_BINS:
        sub = select(cat, lo, hi)

        # 1. The 2021 method, unchanged.
        s21, n21 = stack_2021(sub)
        kept = sub.subset((sub.flux > 0).all(axis=1))
        cov = rest_frame_coverage(kept, GRID_2021)
        old_stacks[lo], old_cov[lo] = s21, cov
        ew21 = equivalent_width(GRID_2021, s21, O3HB)
        cov_o3 = float(np.interp(O3HB.center, GRID_2021, cov))

        # 2. Corrected method: detections only, no extrapolation, L/M*, median, bootstrap.
        spectra = spectra_per_unit_mass(sub, min_detections=MIN_DETECTIONS)
        stack, count = median_stack(spectra)

        def stats(s):
            st, _ = median_stack(s)
            return equivalent_width(GRID, st, O3HB), uv_level(GRID, st), *st

        boot = bootstrap(spectra, stats, n_boot=N_BOOT, seed=lo)
        ew_lo, ew_hi = np.nanpercentile(boot[:, 0], [16, 84])
        uv_lo, uv_hi = np.nanpercentile(boot[:, 1], [16, 84])
        band = np.nanpercentile(boot[:, 2:], [16, 84], axis=0)
        stacks[lo] = (stack, band, count)

        rows.append({
            "mass_bin": f"{lo}-{hi}",
            "n_2021": n21,
            "frac_2021_covering_oiii": round(cov_o3, 3),
            "ew_oiii_hb_2021_method_A": round(ew21, 1),
            "n_corrected": len(spectra),
            "ew_oiii_hb_A": round(equivalent_width(GRID, stack, O3HB), 1),
            "ew_lo_A": round(ew_lo, 1),
            "ew_hi_A": round(ew_hi, 1),
            "uv_lum_per_mass_1e18": round(uv_level(GRID, stack) / 1e18, 2),
            "uv_lo_1e18": round(uv_lo / 1e18, 2),
            "uv_hi_1e18": round(uv_hi / 1e18, 2),
        })
        for md in (10, 15, 20):
            st, _ = median_stack(spectra_per_unit_mass(sub, min_detections=md))
            sensitivity.append({"mass_bin": f"{lo}-{hi}", "min_detections": md,
                                "ew_oiii_hb_A": round(equivalent_width(GRID, st, O3HB), 1)})

    write_csv(RES / "summary.csv", rows)
    write_csv(RES / "ew_sensitivity_to_detection_cut.csv", sensitivity)
    with open(RES / "stacked_spectra.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rest_wavelength_nm"] + [f"L_per_Msun_{lo}-{hi}" for lo, hi in MASS_BINS])
        for i, lam in enumerate(GRID):
            w.writerow([f"{lam:.0f}"] + [f"{stacks[lo][0][i]:.4e}" for lo, _ in MASS_BINS])

    plot_stacks(stacks)
    plot_reproduction(old_stacks, old_cov)
    plot_trends(rows)
    print_table(rows, sensitivity)


def write_csv(path: Path, rows: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def plot_stacks(stacks) -> None:
    fig, ax = plt.subplots(figsize=(9, 5.6))
    for (lo, hi), c in zip(MASS_BINS, COLOURS):
        stack, band, _ = stacks[lo]
        ax.fill_between(GRID, band[0], band[1], color=c, alpha=0.25, lw=0)
        ax.plot(GRID, stack, color=c, lw=1.8, label=label(lo, hi))
        last = np.flatnonzero(np.isfinite(stack))[-1]
        ax.text(GRID[last] + 3, stack[last], label(lo, hi), color=INK, fontsize=9, va="center")
    ax.set_yscale("log")
    ax.set_xlim(250, 590)
    ax.set_xlabel("Rest-frame wavelength (nm)")
    ax.set_ylabel(r"Median $L_\nu$ per solar mass of stars (erg s$^{-1}$ Hz$^{-1}$ $M_\odot^{-1}$)")
    mark_features(ax, 7e19)
    ax.set_ylim(2.5e17, 8e19)
    ax.legend(loc="lower right", fontsize=9)
    ax.set_title("Stacked spectra of galaxies at z = 0.5–1.5, per unit stellar mass "
                 "(shading: 16–84% bootstrap range)", fontsize=10.5, color=INK, loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "stacked_spectra.png", dpi=150)
    plt.close(fig)


def plot_reproduction(old_stacks, old_cov) -> None:
    fig, (top, bot) = plt.subplots(2, 1, figsize=(9, 7), sharex=True,
                                   gridspec_kw={"height_ratios": [2.2, 1]})
    for (lo, hi), c in zip(MASS_BINS, COLOURS):
        top.plot(GRID_2021, old_stacks[lo], color=c, lw=1.8, label=label(lo, hi))
        bot.plot(GRID_2021, 100 * old_cov[lo], color=c, lw=1.8, label=label(lo, hi))
    top.set_yscale("log")
    top.set_ylabel("Mean flux density (μJy)")
    mark_features(top, 13)
    top.set_ylim(0.05, 14)
    top.legend(loc="upper left", fontsize=9)
    top.set_title("2021 method, reproduced exactly: mean of np.interp-ed fluxes", fontsize=10.5,
                  color=INK, loc="left")
    bot.set_ylabel("Galaxies with real\ndata here (%)")
    bot.set_xlabel("Rest-frame wavelength (nm)")
    bot.set_ylim(0, 105)
    bot.set_title("Share of each stack that is measured rather than flat-extended", fontsize=10.5,
                  color=INK, loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "reproduction_2021.png", dpi=150)
    plt.close(fig)


def plot_trends(rows) -> None:
    x = np.arange(len(rows))
    names = [label(lo, hi) for lo, hi in MASS_BINS]
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.2))

    ew = np.array([r["ew_oiii_hb_A"] for r in rows])
    err = np.array([[r["ew_oiii_hb_A"] - r["ew_lo_A"] for r in rows],
                    [r["ew_hi_A"] - r["ew_oiii_hb_A"] for r in rows]])
    a.axhline(0, color=AXIS, lw=1)
    a.errorbar(x, ew, yerr=err, fmt="o", ms=7, color="#257de0", capsize=3, lw=1.5,
               label="Corrected method (±1σ bootstrap)")
    a.plot(x, [r["ew_oiii_hb_2021_method_A"] for r in rows], "o", ms=7, mfc="white",
           mec=INK2, mew=1.5, label="2021 method")
    a.set_xticks(x, names, fontsize=8.5)
    a.set_ylabel("Rest-frame equivalent width (Å)")
    a.set_title("[O III]+Hβ emission strength", fontsize=10.5, color=INK, loc="left")
    a.legend(fontsize=8.5, loc="upper right")

    uv = np.array([r["uv_lum_per_mass_1e18"] for r in rows])
    uerr = np.array([[r["uv_lum_per_mass_1e18"] - r["uv_lo_1e18"] for r in rows],
                     [r["uv_hi_1e18"] - r["uv_lum_per_mass_1e18"] for r in rows]])
    b.errorbar(x, uv, yerr=uerr, fmt="o", ms=7, color="#257de0", capsize=3, lw=1.5)
    b.set_yscale("log")
    b.set_xticks(x, names, fontsize=8.5)
    b.set_ylabel(r"$L_\nu$ per $M_\odot$, 270–290 nm ($10^{18}$ erg s$^{-1}$ Hz$^{-1}$)")
    b.set_title("Near-UV light per unit stellar mass", fontsize=10.5, color=INK, loc="left")
    for xi, v in zip(x, uv):
        b.annotate(f"{v:.2g}", (xi, v), textcoords="offset points", xytext=(9, -3),
                   fontsize=8.5, color=INK)
    fig.tight_layout()
    fig.savefig(FIG / "trends_vs_mass.png", dpi=150)
    plt.close(fig)


def print_table(rows, sensitivity) -> None:
    print(f"{'log M*':>7} {'N 2021':>7} {'% cover':>8} {'EW 2021':>8} {'N new':>6} "
          f"{'EW [O III]+Hb (16-84%)':>24} {'UV L/M (1e18)':>15}")
    for r in rows:
        print(f"{r['mass_bin']:>7} {r['n_2021']:>7} {100 * r['frac_2021_covering_oiii']:>7.0f}% "
              f"{r['ew_oiii_hb_2021_method_A']:>8.1f} {r['n_corrected']:>6} "
              f"{r['ew_oiii_hb_A']:>8.1f} ({r['ew_lo_A']:.1f} to {r['ew_hi_A']:.1f})"
              f"{r['uv_lum_per_mass_1e18']:>12.2f}")
    print("\nEW sensitivity to the detection cut (min detected bands: 10 / 15 / 20):")
    for lo, hi in MASS_BINS:
        vals = [s["ew_oiii_hb_A"] for s in sensitivity if s["mass_bin"] == f"{lo}-{hi}"]
        print(f"  {lo}-{hi}: " + " / ".join(f"{v:.1f}" for v in vals))


if __name__ == "__main__":
    main()
