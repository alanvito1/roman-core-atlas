# Dust web via persistent homology (multiband catalog v1)

Script: `scripts/persistent_web.py` (`gudhi` for cubical filtration; outputs in `outputs/persistent_web/`). 540"×540" patch, point sources flags 0.

## Method
- Two fields: source **density** (log, 6" grid, smoothing of 1.5 cells) and **reddening** (median F158−F213 color per 12" cell, stars AB<19.5, error<0.1; the catalog's `dust_ebv` is not usable: it is ~74–102 and does not vary with color).
- For each field: H0 (components) and H1 (loops) of the sublevel filtration of f ("low regions") and of −f ("high regions"), with the number of features above 0.25/0.5/1 standard deviations and total persistence.
- Null: 300 AAFT surrogates (same power spectrum and same histogram, random phases; rank gaussianization before randomizing). Tests topology **beyond** what spectrum+histogram explain. Same idea as the cosmology papers (arXiv 2604.09148) in another regime.
- Controls (90×90 grid): filament network `-|g|` → 13–15 of the 16 statistics with |z|>3; lognormal and pure Gaussian → 0–1 of 16. The test has power and does not flag false positives.

## Result
Almost all statistics are consistent with a Gaussian field. Two, one in each field, come out consistently below the null:

| Field | Statistic | z (without / with degree-2 detrend) | emp. p |
|---|---|---:|---:|
| density | loops (H1) of dense regions: total persistence | −3.0 / −2.9 | 0.003 |
| reddening | loops (H1) of low-dust regions: total persistence | −2.3 / −2.9 | 0.003–0.03 |

This repeats at three grid resolutions (z between −2.6 and −3.2) and after removing a degree-2 polynomial trend.

**Reading:** there are fewer rings of dense stars / low extinction surrounding dust islands than in a Gaussian field of the same spectrum. That is, the dust forms a more connected network than chance, the expected signature of filaments. It is consistent with the loops and arcs the mosaic showed ([ANALYSIS.md](ANALYSIS.md)).

## Caveats
- **Not confirmed.** The two statistics were seen after looking at 32 per field (a Bonferroni correction would ruin p=0.003). The two fields share the same stars, so they are not independent evidence.
- Single ~9'×9' patch (90×90 and 45×45 grid): low power and possible edge effect (surrogates are periodic, with a 10% Tukey taper).
- The reddening field has cells filled by convolution and uses observed color, not calibrated E(B−V).
- "Web" here is local dust, not the cosmic web.

## How to confirm
Fix the statistic in advance (H1, total persistence, both directions), repeat on other patches of program 1054 (MAST L3/L4) and in F129−F184 color.

## Redone with PSF positions (catalog v2)
`python scripts/persistent_web.py --cat outputs/catalog/gc_multiband_v2.parquet --out outputs/persistent_web/v2 [--detrend 2]`. Practically identical result (positions change ≤0.1", much less than the 6" cell): loops of dense regions in density z = −3.0 (no detrend) and −2.8 (degree 2), p = 0.003–0.007; loops of low-dust regions in reddening z = −2.2 (no detrend) and −2.8 (degree 2), p = 0.03–0.007. Same caveats.
