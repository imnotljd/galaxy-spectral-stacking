# Star formation in distant galaxies from stacked medium-band photometry

Average rest-frame spectra of about 7,500 galaxies at redshift 0.5–1.5 (when the Universe was roughly 4–8 billion years old), built by stacking 25-band photometry from the public CANDELS/SHARDS catalogue, in four stellar-mass bins from 10⁷ to 10¹¹ solar masses.

This began as my 2021 high-school research paper (S.T. Yau High School Science Award, Silver), retypeset in LaTeX in [`paper/li_2021_paper.pdf`](paper/li_2021_paper.pdf) with corrections listed at the end. This repository reproduces that result exactly, fixes a flaw in the original method, and puts numbers and error bars on the main finding.

**Result:** the 2021 conclusion holds. Per unit of stellar mass, low-mass galaxies were forming stars much faster than massive ones at this epoch:

- **Emission lines.** The [O III]+Hβ equivalent width, a measure of light from gas ionised by young stars, falls from **65 Å** in 10⁷–10⁸ M☉ galaxies to **40 Å**, **13 Å** and **−6 Å** (no net emission) in the three higher-mass bins.
- **Young-star light.** Near-ultraviolet (270–290 nm) luminosity per solar mass of stars is about **65 times** higher in the lowest-mass bin than in the highest.

![Stacked spectra per unit stellar mass](figures/stacked_spectra.png)

| log stellar mass | Galaxies | [O III]+Hβ EW (Å), 16–84% range | Near-UV Lν per M☉ (10¹⁸ erg s⁻¹ Hz⁻¹) | 2021 method: EW (Å) | 2021: share of stack measured at [O III] |
|---|---|---|---|---|---|
| 7–8 | 1,019 | 64.8 (58.5 to 69.9) | 27.9 | 68.7 | 84% |
| 8–9 | 3,733 | 40.1 (37.1 to 43.1) | 10.4 | 42.0 | 47% |
| 9–10 | 1,974 | 12.9 (8.2 to 18.3) | 5.7 | 16.3 | 35% |
| 10–11 | 768 | −5.7 (−10.3 to −0.7) | 0.42 | 3.3 | 39% |

![Trends with stellar mass](figures/trends_vs_mass.png)

## Run it

```bash
pip install -r requirements.txt
python scripts/run_analysis.py   # about 30 s; writes figures/ and results/, prints the table above
pytest -q                        # 9 checks, including an exact reproduction of the 2021 numbers
```

The two catalogues are included (gzipped) in [`data/`](data/), so nothing needs downloading.

## What was wrong with the 2021 method

`galstack.stack_2021` re-implements the original notebook line for line; a test checks that it gives the same sample sizes (579, 2,812, 1,794, 695) and the same stacked values to 8 decimal places. Re-running it showed:

1. **Flat extrapolation.** Each galaxy was put onto a common 250–550 nm grid with `np.interp`, which silently holds the end value constant outside the range of the data. Each galaxy's 25 bands only cover part of that range, so much of every stack was copied end values. At [O III], only 35–47% of the galaxies in the three higher-mass stacks had real data (lower panel below). The fix: interpolate only inside each galaxy's own coverage, and stack each wavelength over the galaxies that cover it.
2. **Non-detections averaged as measurements.** Bands with zero error are non-detections; they were averaged in as if measured, 17% of all data points in the lowest-mass bin. The fix: use detected bands only and require at least 15 of 25.
3. **Mean of raw fluxes.** A mean of observed fluxes is dominated by the brightest, nearest galaxies, and says nothing per unit mass. The fix: convert each galaxy to luminosity per solar mass of stars (Lν = 4π D_L² fν / (1+z), divided by stellar mass), take the median, and bootstrap over galaxies for uncertainties.
4. **Unsorted wavelengths.** `np.interp` assumes increasing x; 17 galaxies in the 2021 sample had band wavelengths out of order. The new code sorts them.
5. **"[O II]" is partly the Balmer break.** The 2021 paper read the jump at ~365–375 nm as the [O II] line. At this resolution the Balmer break (364.6 nm) falls in the same place, so the jump cannot be credited to [O II] alone. It is not measured here.

![2021 method reproduced, and how much of it was real data](figures/reproduction_2021.png)

The flaws did not create the trend: the corrected method finds the same ordering and similar values. Part of the reason is that a mean of fluxes leans on the brighter, nearer galaxies, and those mostly do cover [O III] (58–64% of the flux there in the three higher-mass bins, against 35–47% of the galaxies).

## Method (corrected)

1. **Data.** The CANDELS/SHARDS GOODS-N catalogues of Barro et al. (2019): redshifts and stellar masses from FAST SED fits, and fluxes in 25 SHARDS medium bands from 500 to 941 nm (about 17 nm wide) for 35,445 objects.
2. **Sample.** The 2021 cuts: 0.5 ≤ z < 1.5, where the bands reach [O II] and, for the nearer part of the range (z below about 0.88), [O III]; four bins of log stellar mass. Galaxies need at least 15 detected bands.
3. **Per galaxy.** Shift band wavelengths to the rest frame, convert fluxes to Lν per solar mass (flat ΛCDM, H₀ = 70 km s⁻¹ Mpc⁻¹, Ωm = 0.3), interpolate onto a 1 nm grid within the galaxy's own coverage.
4. **Stack.** Median at each wavelength over the galaxies that cover it (at least 25), with 16–84% ranges from 500 bootstrap resamples of the galaxies.
5. **Line strength.** Equivalent width of the [O III]+Hβ bump: area above a straight-line continuum fitted at 455–474 nm and 520–545 nm. On synthetic galaxies passed through the same bands and pipeline, this recovers the injected equivalent width to within about 6%.

Example galaxies, two per mass bin (HST colour composites, 7 arcsec across, made in SAOImage DS9 in 2021):

![HST cutouts](paper/figures/fig1_hst_cutouts.jpg)

## Limitations

- **Selection.** Requiring 15 detected bands favours the brighter galaxies, most of all at low mass. As the cut moves from 10 to 20 bands, the lowest-mass bin's equivalent width moves from 47 to 76 Å ([`results/ew_sensitivity_to_detection_cut.csv`](results/ew_sensitivity_to_detection_cut.csv)); the other bins move by less than 7 Å. The near-UV result barely moves (27–31 vs 0.41–0.44 in the extreme bins).
- **Different galaxies at different wavelengths.** The blue end of each stack comes from the higher-redshift galaxies and the red end from the lower-redshift ones, so the shape of a stack mixes in evolution with redshift.
- **Inputs taken as given.** Photometric redshifts and stellar masses come from the catalogue; their errors are not propagated. The bootstrap captures sample variance only.
- **Low resolution.** At R ≈ 50 the lines are blended ([O III] 4959/5007 with Hβ), and the negative value in the highest-mass bin most likely reflects Hβ absorption by older stars. [O II] is not separable from the Balmer break.

## Data and references

- Barro, G. et al. 2019, ApJS, 243, 22: the CANDELS/SHARDS multi-wavelength catalogue in GOODS-N. Files from the [MAST CANDELS HLSP](https://archive.stsci.edu/prepds/candels/) archive; see [`data/README.md`](data/README.md).
- Pérez-González, P. G. et al. 2013, ApJ, 762, 46 (SHARDS); Koekemoer, A. M. et al. 2011, ApJS, 197, 36 (CANDELS).
- Kriek, M. et al. 2011, ApJ, 743, 168 and Forrest, B. et al. 2018, ApJ, 863, 131: earlier composite SEDs built from medium-band photometry.

## Repository layout

```
data/        Barro et al. (2019) catalogues, gzipped
galstack/    catalog.py (load, join), stacking.py (2021 and corrected stacks), lines.py, cosmology.py
scripts/     run_analysis.py, the entry point
figures/     generated charts
results/     generated CSVs: summary table, stacked spectra, detection-cut sensitivity
paper/       the 2021 paper, retypeset in LaTeX (source, PDF and its figures)
tests/       pytest checks
```
