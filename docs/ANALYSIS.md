# Analysis: completeness, distances between stars, and the dust web

Everything is based on **rendered** images (8-bit, with stretch). Values are in render units and pixels, not photometry or physical distances. Reproduce with `scripts/completeness.py`, `spatial_stats.py`, `control_poisson.py`, `dust_web.py` (tests: `pytest tests`).

## 1. Completeness (injection-recovery, 200 stars per amplitude, FWHM 3 px)
Fraction recovered, after subtracting chance matches (≤4%).

| Injected peak (0–255) | HerbigHaro (sparse) | planetary_nebula1 (dense) | star-forming_region3 (dense) |
|---:|---:|---:|---:|
| 10 | 0% | 1% | 1% |
| 20 | 0% | 1% | 2% |
| 35 | 47% | 3% | 2% |
| 55 | 84% | 5% | 16% |
| 80 | 93% | 9% | 26% |
| 120 | 92% | 25% | 75% |
| 170 | 89% | 74% | 88% |

**Reading:** 50% completeness at a peak of ~35 (sparse field), ~100 to 150 (dense field). The detector threshold rises with the local noise, which in a crowded field is dominated by the confusion of the stars themselves. The ~90% plateau (rather than 100%) comes from mergers with neighboring stars/bright segments. This is **not** purity (false positives): ground truth is missing.

## 2. Distances between stars (projected, 2D)
Baseline catalog vs. Poisson in the same window (Clark-Evans R: 1 = random, >1 = regular, <1 = clustered):

| Image | N | R | ξ(<10 px) | ξ(12–50 px) | ξ(large) |
|---|---:|---:|---:|---:|---:|
| GalaxyCenter | 56,662 | 1.40 | −0.95 | +0.03 | 0.00 |
| star-forming_region2 | 11,075 | 1.21 | −0.86 | +0.11 | +0.03 |
| star-forming_region3 | 6,704 | 1.24 | −0.92 | +0.02 | +0.05 |
| planetary_nebula1 | 2,576 | 1.27 | −1.02 | −0.06 | +0.01 |
| HerbigHaro | 1,303 | 1.22 | −1.16 | −0.03 | +0.13 |

**The detector alone creates this pattern.** Control (100% Poisson synthetic field, same detector, size of star-forming_region2): R goes from 0.99 (true positions) to **1.25** after detection, and ξ(<10 px) = −1.01. In other words, the "repulsion" within a few pixels is an artifact (the detector does not separate close pairs), not physical.

**Real clustering excess at 12–50 px:** in the real field ξ = +0.11 against −0.11 in the control (difference ≈ +0.2) in star-forming_region2. It is the only signal above the detector, and it may be either clusters/nebulosity or a structure of the render; **not confirmed**.
At large scales ξ≈0: the detected stars show no clustering above Poisson, *after* removing a smooth background (the local density filter hides the large-scale gradient, which is dominated by dust).

**There is no physical distance** (no parallax/depth): "relationship between distances" here is only in the plane of the sky.

## 3. The "web" in the galactic center = dust
The cosmic web (galaxies on Mpc scales) does not apply to the bulge. The web-like structure that does exist is the **interstellar dust**: dark filaments in the full mosaic (3617×4000 px, ~3″/px, ~0.12 pc/px at 8 kpc; approximate).
Extraction: multi-scale Frangi on the star-free log-luminance, hysteresis, skeleton; 90 px margin to avoid edge artifacts.

| Measure | Value |
|---|---|
| Total skeleton | 59,460 px; 1,365 components (345 with ≥50 px) |
| Junctions (≥3 branches) | 1,706 (≈29 per 1000 px of filament) |
| Largest component | 1,238 px (≈6 pc) |
| Length tail (Hill, ≥67 px) | power law with α ≈ 2.9 (n=173, **no formal goodness-of-fit test**) |
| Orientation vs. plane axis | weak preference (~+15%) for 40–80°; essentially close to isotropic |

**Largest pattern:** the dust is concentrated in the plane and forms a complex of arcs/loops, a cloud at top-center (position ≈ x 2100–2250, y 1470–1600 px; tile of highest significance, z = 6.5). The network is well connected (many 3-branch junctions), in contrast with isolated filaments far from the plane.

### 3b. Same filament extraction on the Roman data (with WCS): `scripts/dust_web_roman.py`
Frangi (σ=2–8 cells) + hysteresis (percentiles 93/99) + skeleton, same as for the JPG, but on 3″ cells of the **v1 multi-filter catalog** (patch of 4 skycells, ~12′): field A = F158 source density (dust = deficit); field B = reddening (F158−F213 color). Controls, 20 each: (1) random phase of the field itself (same spectrum) and (2) Poisson over a smooth density (no filaments). Figure: `docs/img/dust_web_roman.png`.

| Field | Skeleton (px) | Largest filament | Comp. ≥25 px | Junctions/1000 px | Skeleton excess vs null (phase / Poisson) |
|---|---|---|---|---|---|
| density | 178 | 28 px (84″) | 1 | 33.7 | z = 4.5 / 3.8 |
| reddening | 215 | 34 px (102″) | 3 | 9.3 | z = 2.9 / 3.4 |

- **Result:** the patch is poor in filaments. The skeleton (6.6 and 10.7 px per 1000 px of area) is only 2–4× that of the null, and the largest filament measures ~1.5′. Junctions per 1000 px and orientation relative to the plane (χ² and fraction within <30° of the plane) **do not differ** from the controls (|z| ≲ 2.4 without correction for 24 comparisons).
- **Comparison with the JPG:** the full mosaic has 1,706 junctions and filaments hundreds of px long, but there the dominant dust is the clouds outside the patch. Absolute numbers cannot be compared (field 12× smaller, outside the largest clouds; and the JPG has no WCS to cut out the same region).
- **Honest reading:** there is a modest excess of linear structure above the noise in both tracers (which use the same stars, so they are not independent), but nothing that supports a "web". It agrees with the independent topological analysis in `docs/TEIA_TOPOLOGIA.md` (weak effect, not confirmed). To really test it, more area is needed (the other skycells of program 1054 are not yet on MAST) or the full mosaic with WCS.

## 4. Candidate anomalies (all to be validated)
- **Stellar density** (star-forming_region2): 7 tiles of 100 px with z ≥ 4.3; strongest at (3250, 1150) px, z = 5.9, 44 vs ~19 expected. It may be a cluster or a region with less dust.
- **Dust:** 15 tiles with |z| ≥ 3 in `outputs/baseline/dust_tile_anomalies.csv` (the strongest z = 6.5).
- Very close pairs (<3 px) and nebula cores split into segments are **detector artifacts**, not discoveries.
- Nothing above can be validated without WCS + independent catalogs (see `docs/VALIDATION.md`).

## What is missing to count as science
Calibrated data (FITS/ASDF from MAST), WCS, a real PSF, photometry in magnitudes, purity, and comparison with Gaia/VVV/HST/Herschel.