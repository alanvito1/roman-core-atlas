# Repeated distances and regular structure in the L4 catalog (F158)

Script: `scripts/repeated_distances.py` (output in `outputs/repeated_distances/`). Point sources with flags 0, 4 complete skycells, pixel coordinates (0.055"/px). Idea taken from Erdős's unit distance problem: random points do not repeat distances or directions; an excess of repetition indicates geometric structure (instrument/pipeline), not physics. It is a quality test, not a discovery test.

## Result
| Test | Result |
|---|---|
| **Pixel phase** | **The simple centroid (`x_centroid`, `y_centroid`) is quantized for faint sources.** For AB > 19.5 the positions pile up at the pixel center and edge (fraction 0 and 0.5): modulation of ±35% at AB 19–20.5 and ±85% at AB 20.5–22. Sources with AB < 19 are uniform. `x_psf`/`y_psf` have a small bias (modulation ~2–5%, harmonic 1, p ~10⁻⁵ in the whole sample) and `*_centroid_win` is clean. |
| **Repeated distances** (0.05 px histogram, 183–246 thousand pairs per skycell) | No peaks: max |z| 3.7–5.9 in 1200 bins, the largest at 3.4–3.5 px (0.19"), the deblending scale, not geometric repetition. |
| **Pair anisotropy** (0.5–4") | Harmonics m=2,4,6,8,12 consistent with isotropy. The only marginal one: m=6 above 1 in all four skycells (summed p≈0.02, 5 harmonics tested), not significant. |
| **Halo/spikes of bright stars** (AB<16.5, companions >3 mag fainter, 0.8–5") | No excess of false detections: the companion density is *lower* near bright stars (0.3× at 0.8–1.2"; 1.0× at 3.5–5"), i.e. the catalog loses faint sources in the star's glare, it does not invent them. Uniform angular distribution (χ² 28–43, 35 dof). Control (AB 17.5–18.5) also uniform, with one isolated χ² of 56 (p≈0.014). |

## Practical consequences
- **For astrometry of sources with AB > 19.5, use `x_psf`/`y_psf` (or `*_centroid_win`), not `x_centroid`.** This affects any analysis that depends on fine position (pairs, proper motion, Gaia cross-matching). The multiband catalog v1 uses `ra`/`dec` that come from `ra_centroid`: it is worth checking which position they derive from.
- No regular pattern on the sky and no diffraction spikes contaminating the catalog at the scales tested.

## Limits
- Pairs within the same skycell share stars, so the exponential-null hypothesis for the harmonics is approximate.
- I only tested F158 and only 0.8–5" for spikes; longer spikes and other filters were not checked.
