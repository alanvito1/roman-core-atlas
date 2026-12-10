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
