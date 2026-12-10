# Variability in the initial real GBTDS data (F146) — result: limit of the public catalogs

Script: `scripts/variability_f146.py` (uses `scripts/fetch_mast_cats.py --filters F146 --skycell-regex "267m27x51y29_"`; 15 epochs × 1 skycell, 132 MB of L4 catalogs). **This is not planet detection**: with 3 blocks of 5 epochs (Sep 15, Sep 29, Sep 30; cadence of 20–47 min) it is not possible to see microlensing events (days to weeks) or planetary anomalies (hours, but they need a dense curve).

## What was found
1. **The per-epoch `psf_flux` in the public catalog is not photometrically stable.** Within each night the fractional intra-night rms is 3–5% (median 0.037 on Sep 29 and 0.052 on Sep 30) against a formal error of 0.2–0.4%: reduced χ² ≈ 300 within a single hour. On Sep 15 the median rms is ~26% (that block was discarded). The flux ratio between nights **depends on brightness** (from 0.72 for the faint stars to 0.32 for the brightest), so no global zero point fixes it.
   → A χ² search against the formal error (first version of the script) yields 27 "candidates" and 630 stars with z>3, all dominated by systematics; discarded.
2. **Test used instead:** per-night rms excess over the median of the brightness bin (robust z), requiring the star to stand out (z>5) **on both nights**.
   - Spearman between the z values of the two nights: **0.35** (n=9,454). There are 136 stars with z>5 on both nights, against ~11 expected if they were independent: there is a real persistent excess of per-star scatter.
   - But it is **largely explained by systematics**: these stars have a nearest neighbor at 0.38″ (median) versus 0.71″ for the rest, are brighter (AB 17.0 vs 18.1) and 66% are flagged `is_extended` versus 42% (blends/saturation), with no concentration in skycell position.
   - After removing those with a neighbor <0.4″ and extended ones, **19 candidates** remain (`outputs/f146/persistent_scatter.csv`, figure `docs/img/variables_f146.png`). **They are not confirmed variables**: the residual excess may be systematics (PSF/dithering) that the catalog does not model.

## How to do it properly
- Download the L2 `*_cal.asdf` files (or the per-epoch `coadd`) and redo **forced** PSF photometry with a per-epoch PSF at the catalog positions (e.g. `photutils.psf`), or use the Roman SSC/IPAC L3 light curves when published (MAST describes GBTDS microlensing products generated at IPAC).
- For planets: dense light curves of events (full GBTDS, 12-minute cadence) + a fit with MulensModel/pyLIMA/VBBinaryLensing, not yet installed here.
- Validate candidates against known variables (OGLE/VVV/Gaia DR3 variability), which I did not query (VizieR/SIMBAD unreachable from the environment).

## Second pass: forced photometry on the L2 images (20 exposures)

Data: 20 L2 `*_cal.asdf` exposures of the WFI13 field at (266.326°, −29.083°), 10 visits (06/12/18/24/30) × 2 exposures on 29 and 30 Sep 2026, 111,036 sources in a master list built from the L2 catalogs (`scripts/fetch_mast_cal.py`, `scripts/forced_phot.py`, `scripts/variability_forced.py`). The `asdf`/`roman_datamodels` packages could not be installed (pip was denied), so `scripts/asdf_mini.py` reads the ASDF files itself (YAML + lz4 blocks in pure Python). The sky→pixel mapping is a cubic polynomial fitted to each exposure's own catalog (rms 0.02 px), so no WCS package is needed.

Method: one empirical ePSF per exposure (400 isolated unsaturated stars, photutils `EPSFBuilder`, 4× oversampling); all sources are fitted **jointly** (sparse linear least squares, so neighbours are deblended) with Gauss-Newton position refinement; then ensemble normalisation (smooth zero point per exposure), a sub-pixel-phase correction and co-trending.

Results (all numbers from `scripts/variability_forced.py`):
1. **Repeatability** between the two exposures of a visit (82 s apart, same star): **3.0%** for isolated stars (catalog `psf_flux`: 3.7–5%). The photon-noise limit would be 0.4–0.7%, so the floor is the single-ePSF model (the PSF is undersampled: the flux error varies by ±3% with the star's sub-pixel position).
2. Median per-star rms over the 20 exposures: 2.49% (raw) → 2.26% (phase-corrected) → 1.86% (co-trended).
3. **A dominant instrumental common mode:** PCA of the light curves shows a first component (38% of the variance of the high-scatter stars) that repeats *identically* on both nights (visits 06 and 24 high; 12, 18 and 30 low), i.e. it follows the dither pattern, not the sky. It was removed by co-trending (4 modes).
4. After that, 328 stars of the clean subsample (isolated, local χ² below median; 9,244 stars) still have rms > 2.5× the median of their brightness bin on **both** nights (median rms 8.7%). They are **not** variable stars as far as these data can tell: the lag-1 autocorrelation of their light curves is −0.01 (consecutive exposures 82 s apart are uncorrelated; real variability sampled this finely would be smooth), and the excess correlates with the local χ² of the PSF fit (Spearman 0.53), not with the distance to the nearest neighbour (−0.07). It is unmodelled PSF/pixel-phase systematics.
5. The z score defined from the lower half of the scatter distribution is not a calibrated significance (13,961 stars have z>5; the upper tail is dominated by PSF-mismatch systematics), so no significance is claimed.

**Conclusion:** no variable, microlensing event or transit can be claimed from this data set. With a 2% floor only variations of more than ~10–15% on timescales of hours would be detectable, and none stands out from the systematics. Closing the gap to the 0.5% photon limit needs a spatially varying, phase-aware PSF model (e.g. STPSF/WebbPSF Roman models, not installed here), which is the next step; see `outputs/f146/forced_candidates.csv` for the 328 stars to re-examine afterwards and `docs/img/variables_forced.png`.
