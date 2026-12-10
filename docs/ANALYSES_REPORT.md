# Report: crossing recent mathematics with the Galactic Center (Roman)

**Data:** MAST L4 catalog (program 1054), 4 skycells (~9'×9'), 169 thousand sources in F158 and up to 6 additional filters, Gaia DR3 (matches only 250 sources, 0.15%). Catalog v2 = PSF positions (see the "Correction made along the way" section). **Overall result: no discovery; one hint to be confirmed; one real catalog defect fixed.**

## 1. Recent mathematics that applies
Of the papers collected (190), only two verified results have a use here, and neither generates a discovery on its own:
- **Erdős unit distance conjecture** (refuted, May/2026; checked by specialists): inspired the repeated-distances test.
- **KLS conjecture** (proved, Oct/2026; verification still by the authors themselves): only theoretical, for Bayesian samplers.
The Riemann proofs are disputed and do not apply. The useful methods came from statistics (persistent homology, spacing ratios), not from the "solved problems".

## 2. Results
| Analysis | Question | Result | Status |
|---|---|---|---|
| [Close pairs](WIDE_BINARIES.md) | Are there wide binaries (0.3–2.5")? | Below 0.5" it is a detector artifact (only 50% have a counterpart in another filter at 0.2–0.3", versus 99% when the neighbor is at >0.7"). From 0.5" to 2.5", smooth ξ(θ): **no signal** (not even with AB<21). | Null; needs proper motion |
| [Dust web](WEB_TOPOLOGY.md) | Does the dust have topology beyond a Gaussian field? | Fewer loops than chance (z ≈ −3 in density, −2.3 to −2.9 in reddening), stable at 3 resolutions and with the trend removed. Controls have power. | **Hint, not confirmed** (statistic chosen a posteriori, single patch) |
| [Regularity](REGULARITY.md) | Is there geometric structure/artifacts? | No repeated-distance peaks, no anisotropy, no diffraction spikes. **Simple centroid quantized to the pixel for AB>19.5.** | Quality finding (fixed) |
| [Random matrices and Benford](OUT_OF_THE_BOX.md) | Ginibre/GUE-like repulsion? Do fluxes follow Benford? | No sample near Ginibre (max ⟨r⟩ 0.69 versus 0.743); clustering at ~2". Benford ok (MAD 0.004–0.005) from a wide distribution in log-flux, not from a law. | Null; MAD works as a depth thermometer |
| [Numerology](NUMEROLOGY.md) | Do constants (φ, π, e, primes, Fibonacci) show up? | 2 of 55 tests with p<0.05 (nulls: 2.3 ± 0.9); nothing in primes/Fibonacci. Positive control detects a 0.2% signal. | Null |

## 3. Correction made along the way
The catalog's `ra`/`dec` came from the simple centroid, quantized to the pixel for faint sources (modulation of ±35% to ±85% for AB 19–22). I rebuilt it with `ra_psf`/`dec_psf` (`build_catalog.py --pos psf`, `build_catalog_multiband.py --pos psf`): the median cross-filter separation dropped from 12 to 5 mas and the Gaia one from 23 to 15 mas. The conclusions above did not change.

## 4. What is missing to confirm
1. **Binaries:** second Roman epoch (program 1054) for common proper motion in 0.5–2.5" pairs.
2. **Web:** other patches of program 1054 with the statistic fixed in advance (H1, total persistence) and F129−F184 color.
3. **Counterpart < 0.5":** test the cross-filter matching radius (not tested) and inject single stars to measure the detector's splitting rate (requires calibrated images).

## 5. Reproduction and caveats
Scripts: `close_pairs.py`, `persistent_web.py`, `repeated_distances.py`, `out_of_the_box.py`, `numerology.py` (`pip install gudhi` for the second). General caveats: single patch, multiple comparisons in the topology tests, the catalog's `dust_ebv` column unusable (74–102), "web" here is local dust and not the cosmic web. This session's changes and docs are **uncommitted**.
