# LMC time series (MAST program 1018, "CAR 166 Crowded Field Time Series")

Script: `scripts/lmc_timeseries.py` (download: `scripts/fetch_lmc.py --program 1018 --sky 082m68x58y30 --filter F146 --visits 0 --dest data/lmc_ts`). Figure: `docs/img/lmc_timeseries.png`. Candidates: `outputs/lmc/variables.csv`; they are the "variable candidates" layer of `locator/lmc.html`.

**Data:** 216 visits in F146 over ~7 h (Nov 17, 2026, ~1.9 min cadence), skycell `082m68x58y30`, one L4 catalog per visit. Each visit is shallow (~2,700 sources, median F146≈21.6) and the footprint is a strip of only ~0.0005 deg² (≈1.7 arcmin²). **2,390 stars** are detected in ≥80% of the visits; 323 of them have F146<20.

## Photometric repeatability

| | median rms over 216 visits |
|---|---|
| `psf_flux` from the L4 catalog | 70 mmag |
| Kron magnitude (`kron_abmag`), raw | 54 mmag |
| Kron + per-visit ensemble zero point + 2nd-order polynomial in x, y | **42 mmag** |

By magnitude (corrected Kron rms vs the catalog's own error): F146 17–18: 43 vs 2 mmag; 18–19: 65 vs 2; 20–21: 38 vs 6; 21–22: 40 vs 11. **The catalog errors underestimate the real scatter by 5–20×.** `psf_flux` of a single star fluctuates ±10% between consecutive visits (claimed error 0.3%); the Kron magnitude scatters ~4.5%. As in the Galactic Center forced photometry (2–3%), single undersampled exposures set a floor far above the photon limit. The light curves therefore use Kron magnitudes.

## Sensitivity (injection–recovery on the real, corrected light curves)

Sinusoids with a random phase were added to every star; detection = smooth-variability statistic V>4 (standard deviation of 9-visit bins divided by their noise expected from the point-to-point scatter) and amplitude above the noise. Recall (%) for a peak-to-peak amplitude, period 14 h (RR Lyrae-like, solid) / 3 h:

| amplitude (mmag) | F146 15–18 | 18–19 | 19–20 | 20–21 | 21–22 |
|---|---|---|---|---|---|
| 100 | 15 / 17 | 3 / 5 | 6 / 9 | 12 / 15 | 9 / 16 |
| 200 | 40 / 85 | 8 / 18 | 24 / 43 | 50 / 75 | 44 / 67 |
| 400 | 90 / 94 | 59 / 96 | 70 / 89 | 86 / 94 | 80 / 90 |
| 800 | 94 / 94 | 96 / 99 | 91 / 94 | 96 / 98 | 95 / 98 |

So **only variables with peak-to-peak amplitude ≳0.3–0.4 mag** are recovered (>80%); below 0.1 mag nothing is. RR Lyrae and eclipsing binaries with such amplitudes are within reach; Cepheids and long-period variables (hours to days) are not, with a 7-hour window.

## What was found

- 17 stars with F146<20 pass the thresholds (5.3% of the bright sample). **14 of them are instrumental:** all fade by 1–2.4 mag over the last ~1.5 hours with the same shape (correlation 0.85–0.98 with each other, or the star drops out of the catalog at the end). They are a systematic of the last visits, not stars.
- The remaining **3** (F146=16.2–16.7, amplitude 0.27–0.49 mag) have lag-1 autocorrelation near zero (−0.12 to +0.13) while a smooth stellar variation should be strongly positive (>0.4): consistent with noise or blends. **No variable star is confirmed.**
- The SIMBAD ground truth (6,525 objects in a 0.25° cone, 632 RR Lyrae, 1,478 eclipsing binaries, 101 Cepheids from the OGLE-type catalogs) is **almost useless for this footprint**: only 21 SIMBAD objects fall inside it (2 RR Lyrae, 3 eclipsing binaries, 7 long-period variables); the two RR Lyrae have a median V of 2.8 (not detected, consistent with their ~0.3–0.5 mag amplitudes and the 7-hour window). So the recall above comes from injection, not from known variables.

## Limits

- One skycell (the other, `082m68x58y29`, was not downloaded); only L4 catalogs, so no image-level forced photometry (which gave 1.9% in the Galactic Center after co-trending). That could lower the floor; the L2/L3 images were not downloaded.
- The ensemble correction cannot remove effects that depend on the star (crowding, blends); the V statistic uses the point-to-point scatter as noise, so correlated noise inflates it.
- Window of 7 h: periods ≳1 day are not measurable.
