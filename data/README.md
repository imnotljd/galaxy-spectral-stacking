# Data

Both files are public High Level Science Products from the CANDELS survey, released with
Barro et al. (2019, ApJS, 243, 22), and are stored here gzipped and otherwise unchanged.

| File | Contents |
|---|---|
| `hlsp_candels_hst_wfc3_goodsn-barro19_multi_v1_mass-fast-cat.txt.gz` | FAST stellar-population fits: ID, z, log stellar mass (`lmass`), log specific SFR (`lssfr`) and more, 35,445 rows |
| `hlsp_candels_hst_wfc3_goodsn-barro19_multi_v1_photometry-shards-cat.txt.gz` | SHARDS medium-band photometry: for each of 25 bands, effective wavelength (nm), flux (μJy) and flux error, 35,445 rows |

Source: MAST, <https://archive.stsci.edu/prepds/candels/> (GOODS-N catalogues, v1).

In the photometry file, a flux of 0 means no data in that band, and a positive flux with
an error of 0 marks a non-detection. The corrected method uses only bands with a
positive error.
