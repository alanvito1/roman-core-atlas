# Comparison and validation sources

## What we know about the images
From the [NASA page](https://science.nasa.gov/asset/roman/galactic-center/): center **RA 17:45:40.04, Dec −29:00:28.1** (Sgr A*), field **3.42° × 3.35°** (~1,600 light-years), filters F062/F106/F158/F184/F213, proposal 1054 (T. Barclay), observations Oct 7–8, 12, 19–20, 2026. The downloaded `galactic-center_mosaic_…jpg` (3617×4000) is the 25 MB version of the full mosaic. **There is no WCS** in the public images: the first step to validate is a *plate solve* against Gaia using the center + scale above.

## Gaia matching (plate solve): **did not converge**
I downloaded Gaia DR3 (610,633 sources with G<17 in a 2.4° cone around Sgr A*, no truncation: `scripts/fetch_gaia.py`) and tried to solve the rotation, scale, mirroring and offset of the JPG mosaic (`scripts/plate_solve.py`). Three attempts, **none valid**:

| Attempt | Detections | Gaia | Significance (null test) | Problem |
|---|---|---|---|---|
| 1 | 4,000 (noisy) | G<15.5 | z=4.5; 7,093 matches ≈ chance | scale/offset at the edge of the search |
| 2 | 1,179 (high contrast) | G<15.5 | 2,3σ | scale 3.50″/px = upper limit |
| 3 | 503 (brightest) | G<12.5 | 3,5σ (62 vs 39±7) | scale 3.11″/px ≈ upper limit |

**Probable cause:** at 3″/px (the image was downsampled ~27× from the original) almost only diffuse glow and grain remain; the few isolated stars are insufficient and the relation between the brightness in the render and Gaia G is weak. I did not write any WCS, to avoid introducing errors.
### 12.5% version (12188×13478 px, 305 MB): also did not converge
I downloaded the 12.5% version (`data/galactic_center_125/`, outside git); the stars are resolved and show diffraction spikes, but the matching still produced no valid solution:

| Attempt | Method | Result |
|---|---|---|
| 4 | `plate_solve_hires.py`, equatorial frame, 6,000 brightest detections × Gaia G<12.5, rotation 0–360° | z=4.5; null test 0,5σ (302 vs 291±23) |
| 5 | same, **galactic** frame (the Milky Way plane is horizontal), rotation ±10° | z=3.3; null test 1,9σ |
| 6 | `plate_solve_pairs.py`: voting by pairs of **blue** stars (foreground, bright in both the render and Gaia), without assuming orientation | z≈3; peak at the edge of the scale range (0.95 → 1.24″/px); equal peaks in both parities = artifact |

**Reading:** the brightness of the orange bulge stars in the render (near-infrared) has no relation to the Gaia G magnitude (heavily reddened), and the render has stretched contrast/saturation. Matching by density or by brightness does not work; pair voting does not either, at least without normalizing the number of pairs per scale. No WCS was written. The scripts remain in the repository as documented attempts.
**Possible next steps:** (a) real FITS/ASDF data from MAST, which carry a WCS (the most reliable route; I have not yet checked whether they were published); (b) manual anchors: identify by hand 4–6 bright, isolated stars (including in labeled cutout images) and fit the WCS by least squares; (c) match against a near-infrared catalog (2MASS/VVV/UKIDSS) instead of Gaia, which matches F158/F184 better (VizieR did not respond from here; try via IRSA/MAST).

### Real data on MAST: **already published** (verified on Dec 10, 2026)
`astroquery.mast.MastMissions(mission='roman')` responds from here. Program **1054** (MAST title: "CAR-910 Early GBTDS observations"), covering the Galactic Center on Sep 15–Oct 20, 2026, with L3/L4 mosaics per *skycell* (~4.6′) in filters F062, F087, F106, F129, F146, F158, F184 and F213, all `PUBLIC`. Each skycell has `*_coadd.asdf` (L3, ~500 MB, with WCS), `*_segm.asdf` (L4, ~100 MB), `*_cat.parquet` (L4, ~12 MB, **source catalog**) and a PNG preview. The central skycell (`267m27x51y29`) is the one at RA 266.4546, Dec −29.0260. I downloaded the F158 catalog and preview into `data/mast/` (outside git). This makes the JPG plate solve unnecessary: the catalog already has RA/Dec and can be cross-matched directly with Gaia.
**Cross-match with Gaia DR3 (first real result):** `scripts/crossmatch_gaia.py` on the central skycell, F158 (`cat.parquet` catalog: **42,956 sources**, with ra/dec, `psf_flux`, `kron_abmag`, `det_significance`, `sharpness`, `dust_ebv`, flags). Gaia G<17 corrected for proper motion to 2026.8: 82 stars in the skycell (extinction at the center is strong).

| Radius | Gaia recovered | Control (Gaia shifted 3–10″) | Significance |
|---|---|---|---|
| 0.5″ | 79/82 (96%) | 30±4 | 13σ |
| 0.15″ | 73/82 (89%) | 3±1.7 | **42σ** |

Roman−Gaia astrometry: systematic offset of ~−28 mas in Dec (≈−2 mas in RA), scatter ~40 mas; median |Δ| = 26 mas (of order 0.5 px of 0.055″/px). The 7 stars with G<14.5 have larger residuals (50–125 mas), consistent with saturation/centroiding of the brightest ones. Of the Gaia stars in the 12<G<14 range, 62% were recovered (the bright ones saturate). **Limit:** this is ONE skycell (4.6′ out of ~3.4°) and ONE filter; it still needs to be repeated on the others and the purity of the Roman catalog measured (most of the 42,877 sources without Gaia are expected: Gaia does not see the reddened/faint bulge stars).

### v0 catalog (F158, all public skycells): `scripts/build_catalog.py`
**Real public coverage:** MAST only has **4 skycells** with F158 (a partial visit with 232 sources was ignored), forming a patch of ~81 arcmin² (≈0.13°×0.17°, |b|<0.14°) around Sgr A*, **not** the 3.4°×3.35° of the first-light mosaic. The other filters are also sparse (F062:13, F087:8, F106:5, F129:5, F184:13, F213:21 entries, F146:60).
Result: **169,560 sources** (after removing 5,642 duplicates in the overlap), density ~2,100 sources/arcmin², median AB(kron) 18.9 and p99 of 22.0. Cross-match with Gaia (0.15″, PM corrected): 262 sources with a counterpart; the 4 individual skycells give 83–89% of Gaia stars recovered, 32–42σ over the control, with systematic offsets of −14 to −28 mas in Dec. Output (gitignored): `outputs/catalog/gc_f158_v0.parquet` with id, ra/dec, l/b, fluxes, AB, `det_significance`, `sharpness`, `is_extended`, `dust_ebv`, flags and `gaia_source_id/G/bp_rp`.
**Caution:** 29% of the sources come out flagged `is_extended` (48,513), which is physically implausible: it is blending in a super-crowded field. Do not treat them as galaxies.

### v1 multi-filter catalog (`scripts/fetch_mast_cats.py`, `scripts/build_catalog_multiband.py`)
I downloaded from MAST the L4 catalogs and previews of F062, F087, F106, F129, F184 and F213 on the same 4 skycells (140 files, 862 MB, outside git). F146 (GBTDS time series, 20+ epochs per skycell) was **not** downloaded. There is more than one visit for some filters (F062, F087, F184, F213); for each skycell/filter I use the visit with the most sources and discard the partial ones. v1 starts from v0 (F158) and attaches the nearest source (≤0.1″) in each filter: 169,560 sources × 48 columns.

| Filter | Sources in filter | Matched to F158 | Median sep. | Median AB (catalog) |
|---|---|---|---|---|
| F062 | 16,411 | 3.4% | 22 mas | ~23 |
| F087 | 23,707 | 6.4% | 26 mas | ~23 |
| F106 | 113,240 | 45.9% | 21 mas | ~23 |
| F129 | 197,626 | 83.5% | 12 mas | ~21 |
| F184 | 167,423 | 76.3% | 13 mas | ~17.6 |
| F213 | 172,665 | 66.8% | 16 mas | ~17 |

107,585 sources have ≥4 of the 5 near-infrared filters. AB colors (median, p5–p95): F106−F158 = 4.8 (1.1–6.5); F158−F213 = 1.6 (0.6–2.8); F106−F213 = 6.4 (2.4–8.3). Colors this red confirm the enormous extinction toward the center; the blue (F062/F087) detects almost nothing (only 3–6% of the F158 sources).
**Caveats:** the magnitudes are the catalog's `kron_abmag` and the filters have different exposures/depths (the medians are not comparable to each other); the median separation of 12–26 mas indicates real matches, but at a density of 2,100 sources/arcmin² there are still false matches (~2% at 0.1″) in filters with many more sources than F158. I did not apply an extinction correction nor check the photometric calibration between visits.

### Reddening map (`scripts/reddening_map.py`, figure in `docs/img/reddening_map.png`)
Median of AB colors per 12″ cell (63×62 cells; non-extended stars, error <0.1 mag, F158<19.5 to reduce censoring bias; ≥12 stars per cell) in two independent colors: F158−F213 and F129−F184. Since there is no absolute reddening without an intrinsic color, the map is **relative** (the intrinsic color only shifts the scale).
- F158−F213 per cell: median 1.52 mag (p5–p95: 1.20–1.93); the contrast goes from ~0.3 to 2.6 mag in the most extreme cells.
- The two colors agree: Spearman **0.88** between the maps. The structure is real reddening, not noise, and there is a maximum at the center of the field (Sgr A* region).
- **Extinction law:** the slope E(F129−F184)/E(F158−F213) is 1.79 by total least squares (OLS 1.45, underestimated by noise on the x axis), which corresponds to **α≈2.3** in A_λ∝λ^−α using reference wavelengths. It is compatible with the literature range for the Galactic Center (~2.0–2.3), but it is a rough estimate: I used reference λ, without integrating over the filters, without correcting for the broadband effect under strong extinction and without checking the photometric calibration.
- **Failures and discards:** the first version used F106−F158 and gave a negative slope (meaningless α): F106 only detects 46% of the sources (the least reddened ones), a censoring bias. It was replaced by F129−F184.
- **The catalog's `dust_ebv` is not usable:** it is 74–102 mag and has Spearman ≈0 with the color; probably a saturated large-scale dust map value in this direction. Ignore it.
- Correlation with source density: Spearman 0.07 (i.e. fine-scale reddening does not explain the density at the 12″ scale).
**Pending:** compare with the dust web from the JPG (requires the JPG's WCS, which we do not have; but MAST has georeferenceable `preview.png` files for the skycells) and with Herschel/Hi-GAL maps.

### Comparison with the JPG dust web: **registration not solved**
To compare the dust of the JPG (no WCS) pixel by pixel with the Roman reddening map (with WCS), I tried to locate the 4-skycell patch inside the 12.5% JPG (`scripts/register_jpg.py`: masked normalized cross-correlation, parity × rotation × scale, 2600 px window around Sgr A*):
- **F158 source counts × JPG luminance:** NCC 0.31, z=3.3, rotation/scale at the edge of the search, competing hypotheses tied. Failed.
- **F158 flux × JPG luminance:** NCC 0.50 with parity −1 (l increases to the left, as expected), rotation between −5° and 0° and center at (4830–4880, 8440±20) px of the 12.5% JPG, consistently across all hypotheses. But the plateau is flat in rotation and scale (NCC 0.41–0.50 for scales 0.78–1.00″/px and ±10°), i.e. only the large-scale brightness of the nuclear star cluster (NSC) is matched: **it gives the approximate position of the patch, not the orientation or the scale**.
- **F158−F213 color (direct dust tracer) × high-pass JPG:** correlations of ±0.15 at random positions, with no consistent peak. No detectable dust-to-dust correlation.
Conclusion: with the JPG (a render with strong stretch, ~3.5× lower resolution than the original) and a patch of only 12′, there is not enough dust detail to register the image. It stays as a negative result. The quantitative comparison of the web (junctions, tail exponent, orientation) remains on the JPG only; Roman has the reddening map (above) with WCS, and the natural next step is to apply the same filament extraction to that map and compare the statistics, with no registration needed.

## Catalogs and surveys to cross-match
Verified (they appear in the recent literature collected in `research/`):
- **Euclid Deep Bulge Survey**, 150 M stars ([arXiv:2612.00156](https://arxiv.org/abs/2612.00156)): counts and IMF in the bulge.
- **Chandra Legacy Survey** 4°×6° around Sgr A* ([arXiv:2611.40357](https://arxiv.org/abs/2611.40357)): X-ray counterparts.
- **JWST NIRCam/MIRI multi-epoch** of the Galactic Center ([arXiv:2611.24110](https://arxiv.org/abs/2611.24110)): morphology/variability.
- **HST, proper motions in Baade's window** ([arXiv:2611.26961](https://arxiv.org/abs/2611.26961)): reference kinematics.
- **PIGS** ([arXiv:2611.37794](https://arxiv.org/abs/2611.37794)): photometry/metallicity of the inner bulge.
- **Gaia DR3/DR4** (microlensing: [arXiv:2612.04044](https://arxiv.org/abs/2612.04044)).

Known to me, but **not verified in this session** (confirm access): VVV/VVVX (VISTA, bulge IR), GALACTICNUCLEUS (HAWK-I, nucleus), 2MASS, Spitzer GLIMPSE, Herschel Hi-GAL (dust column maps: ideal for validating the "dust web"), MeerKAT (radio).
**Access:** the Gaia archive works through **asynchronous** queries (the synchronous one timed out and the default limit truncates at 50,000 rows); VizieR did not respond from here.

## How each analysis would be validated
| Analysis | Independent validation |
|---|---|
| Detection/completeness | Gaia (bright stars), HST/JWST (same area, deeper) |
| Distances/clustering | same catalogs, same completeness mask |
| Dust web | Hi-GAL / extinction maps (A_K) |
| Planets (microlensing) | MOA/OGLE/KMTNet, events in common with the GBTDS field |

## Would Lean apply?
**Almost not at all.** Lean verifies mathematical proofs, not data or scientific code. Where it could fit: formalizing purely statistical lemmas (e.g. unbiasedness of the Landy-Szalay estimator) — enormous work for little benefit here. The "validation" that matters in this project is empirical: **automated tests** (`pytest tests`), **injection-recovery**, **synthetic controls** and **cross-matching with independent catalogs**. The merit of the recent Lean episodes (Riemann proof) is the habit of *independent, reproducible auditing*, which can be copied without Lean.

## Comparison with Herschel Hi-GAL dust (column density)

`scripts/higal_compare.py` compares the Roman F158−F213 colour map (12″ cells, 1,919 cells) with the public Hi-GAL PPMAP dust column density and temperature of the tile centred on l=0° (Marsh et al.; Cardiff ViaLactea archive, 6″ pixels, ~12″ resolution; downloaded to `data/higal/`, not redistributed). Figure: `docs/img/higal_vs_roman.png`; numbers in `outputs/reddening/higal_vs_roman.csv`.

| Quantity | Spearman with Roman F158−F213 | Null (Hi-GAL map shifted by 1–4′, 32 shifts) |
|---|---|---|
| N(H2), raw maps | −0.22 | −0.07 ± 0.13 |
| N(H2), high-pass maps (σ = 4 cells) | −0.10 | −0.02 ± 0.03 |
| dust temperature | +0.32 | not computed |

Hi-GAL gives N(H2) ≈ 550×10²⁰ cm⁻² (p5–p95: 292–1,771) and T ≈ 26 K in these cells. **Result: no positive correlation, so the Roman reddening map is NOT validated by Hi-GAL in this 12′ patch, and the dust web cannot be called confirmed.** The (weak, negative) sign is expected from the geometry and the selection: the Hi-GAL column integrates the whole line of sight through the Central Molecular Zone, which is optically thick in the near infrared (that column corresponds to A_V of tens of magnitudes), while the stars that survive the detection cuts are mostly in front of or at the edge of the dust, and in the highest-column cells background stars drop out, leaving a bluer foreground sample (censoring). The high-pass anti-correlation is ~2.7σ against the shifted-map null and is probably this selection effect, not a physical result. A proper test needs the full mosaic, a foreground-subtracted column map and a model of the star distribution along the line of sight.
