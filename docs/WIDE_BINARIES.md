# Very close pairs and wide binaries (multiband catalog v1)

Script: `scripts/close_pairs.py` (tables in `outputs/close_pairs/`). Sample: point sources, flags 0, AB_F158 < 19 (59,783 sources; 51,107 with F129+F184), ~9'×9' field.

## Result
1. **Pairs < 0.5" are largely an artifact of the MAST catalog in F158.** The fraction of sources with a counterpart in F129 drops from 99% (neighbor > 0.7") to 89% (0.4–0.5"), 63% (0.3–0.4") and 42% (0.2–0.3"); in F106 and F213 the drop is similar. A real star shows up in the other filters. The excess of pairs I had seen earlier at 0.3–0.5" (ξ = +0.49, F158 only) disappears when F129+F184 is required (ξ < 0 at those scales). It also shows up as a deficit of real pairs below ~0.5" (resolution limit).
2. **From 0.5" to 2.5" there is no break in ξ(θ)**: a smooth, decreasing curve (ξ ≈ 0.12 → 0.01 from 1" to 25") that follows the large-scale clustering. It changes with the smoothing of the null (30" vs 15"), so it is clustering below the null's scale, not a binary signal. Binary excess above the trend: ≲ 1–2% per star (rough, uncalibrated estimate).
3. **Color**: only ~3% of pairs (F129−F184) and ~1.5% (F158−F213) have both members with the same color, equal to the background at any separation. That is, the resolved pairs (> 0.5") are distinct stars, not one split star. Caveat: equal color does not separate a real binary from a chance pair, and the photometric errors are small, so |z|<2 is a strict criterion.

## What this does NOT show
- It does not detect wide binaries: the density (~0.18 sources/arcsec²) gives ~1 chance neighbor per star within 1.5", so a signal of a few % is lost in the clustering noise. Binarity requires common proper motion (Gaia only matches 0.2% of the sources here) or a future Roman epoch.
- Part of the drop in counterparts at < 0.5" may be an effect of the cross-catalog matching (match radius). I did not test the radius.
- There are no calibrated images here (only L4 catalogs), so I did not run single-star injection to measure the detector's splitting rate.

## Next steps
- Second Roman epoch (program 1054) for common proper motion in 0.5–2.5" pairs.
- Test the matching radius in `build_catalog_multiband.py` against the counterpart rate.

## Redone with PSF positions (multiband catalog v2)
`build_catalog.py --pos psf` + `build_catalog_multiband.py --pos psf` (ra/dec = `ra_psf`/`dec_psf`; centroid stored in `ra_centroid`/`dec_centroid`). Outputs in `outputs/close_pairs/v2_mag19` and `v2_mag21`.
- **Cross-filter matching improves**: median F158→F129 separation from 12 to 5 mas (F184 and F213: 13/17 → 8); Gaia 23 → 15 mas.
- **AB<19: same conclusion.** Counterpart in F129 99% for neighbor > 0.7", ~90% at 0.4–0.5", 67% at 0.3–0.4", 50% at 0.2–0.3" (slightly better than in v1: 42%). Smooth ξ(θ), no break at 0.5–2.5".
- **AB<21 (faint sample included, 89 thousand sources with F129+F184): no binary signal.** ξ = +0.02 to +0.06 at 0.5–2.5" (30" null), no break. Counterpart in F129: 94% at 0.5–1.5", 88% at 0.4–0.5", 72% at 0.3–0.4". In color, pairs with both members of the same color: 10% (0.3–0.4"), 7% (0.5–1"), 5% (>2.5"): an excess of a few % of same-color pairs near 0.5", compatible with split stars or binaries of similar color; not separable here.
