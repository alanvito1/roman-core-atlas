# Detection baseline (photutils) — results

`python scripts/baseline_detect.py --all` · public **rendered** images (8-bit, with stretch): counts come from the render, not from scientific photometry.

| Image | Pixels | Sources | Sources/Mpx |
|---|---|---:|---:|
| HerbigHaro | 1716×966 | 1,303 | 786 |
| planetary_nebula1 | 1520×856 | 2,576 | 1,980 |
| planetary_nebula2 | 671×378 | 425 | 1,676 |
| star-forming_region2 | 3404×1914 | 11,075 | 1,700 |
| star-forming_region3 | 2690×1515 | 6,704 | 1,645 |
| **GalaxyCenter (mosaic)** | 8550×4812 | **56,662** | 1,377 |

According to NASA, the public mosaic contains ~300 M stars, so the 8550×4812 px render resolves only a fraction (~0.02%): the 41 Mpx image does not have enough pixels for that. Native data (MAST) is indispensable.

## What we learned
1. DAOStarFinder with a fixed FWHM (3 px) picks up the faint stars and **misses the bright ones** (saturated, with diffraction spikes). Solution: 4 scales (3/6/12/24 px) + a segmentation pass at a high threshold (`bright_segment`).
2. The cores of bright nebulae are split into false segments; point-source vs. extended classification is still missing.
3. We have **not yet measured completeness or purity** (this needs injected synthetic stars and/or ground truth, e.g. HST/Gaia).

# Planet finder (microlensing)

Planets in the bulge are found through **microlensing** in light curves (Roman GBTDS), not in static images. `scripts/planet_search.py` fits a simple lens (PSPL) and scans the residuals for short anomalies.

Test with synthetic curves (15 min cadence, 0.6% noise, *toy* Gaussian anomaly):

| Anomaly amplitude (% of source flux) | Recovered |
|---:|---:|
| 0.5% | 0/20 |
| 1% | 3/20 |
| 2% | 10/20 |
| 5% | 20/20 |
| 20% | 20/20 |

False alarms on curves without a planet: 0/60. **Limits:** the anomaly is not a real binary lens, the noise is white and optimistic, with no gaps or systematics. Real candidates require a fit with MulensModel/pyLIMA/VBBinaryLensing.
