# Roman Core Atlas

> An open, collaborative map of the **center of the Milky Way** built from the first images of the **Nancy Grace Roman Space Telescope** (NASA, Dec 7, 2026): source detection, cataloging, cross-matching with Gaia/SIMBAD/Chandra/Euclid, and an object locator.

*English: an open, community-driven atlas of the Galactic Center built on the first-light images of NASA's Roman Space Telescope: source detection, cataloging, cross-matching with Gaia/SIMBAD/Chandra/Euclid, and an object locator.*

**Status:** early stage (pre-launch). Contributions will be welcome after the public release.

## Why
The Galactic Center mosaic (28 fields, ~300 million stars, 8550×4812 px in the public version) is unprecedented. The region is extremely crowded: stars overlap, and there is dust and nebulosity. Detecting and cataloging these sources well is an open problem, and there is still no official Roman tool for it (the Roman project says it does not plan to create new analysis tools and relies on the existing Python ecosystem).

## Principle: don't reinvent the wheel
Instead of writing everything from scratch, the project **integrates** existing tools and **focuses on the Galactic Center**. See [docs/TOOLS.md](docs/TOOLS.md).

## Roadmap
See [docs/ROADMAP.md](docs/ROADMAP.md). Summary:
1. **Data**: download and document the public images (done; script below).
2. **Detection**: classical baseline (photutils) already done, see [docs/BASELINE.md](docs/BASELINE.md) → PSF photometry → deep-learning detector for crowded fields (first version: [docs/DL_DETECTOR.md](docs/DL_DETECTOR.md)).
   **Planets**: microlensing anomaly finder on light curves (`scripts/planet_search.py`); planets do not show up in static images.
3. **Catalog**: source table with coordinates (WCS), fluxes and uncertainties, in astropy/FITS/Parquet format.
4. **Cross-matching**: Gaia, SIMBAD, VizieR, Chandra, Euclid; flag new sources / sources without a counterpart.
5. **Locator**: web viewer (HiPS/Aladin Lite) with search by coordinate or name.
6. **Discoveries**: candidate anomalies (planetary nebulae, Herbig-Haro objects, star-forming regions) with validation.

## Getting started
```bash
pip install -r requirements.txt
python scripts/download_images.py      # ~145 MB in data/galactic_center/
```
The public images are **rendered JPG/PNG files**, not calibrated science data: they are good for prototyping. Real FITS/ASDF data will come from the MAST archive when available.

## Analyses
- [docs/ANALYSIS.md](docs/ANALYSIS.md): completeness, distances between stars (against a Poisson control), dust web, anomalies.
- [docs/VALIDATION.md](docs/VALIDATION.md): comparison sources and the (limited) role of Lean.
- [docs/KNOWN_OBJECTS_AUDIT.md](docs/KNOWN_OBJECTS_AUDIT.md): SIMBAD cross-match, colours of named classes, what can be wrong in the map.
- [docs/CURIOSITIES.md](docs/CURIOSITIES.md): facts about the field tied to what we measured.
- [docs/CLUMPS.md](docs/CLUMPS.md): are the small bright-star groups unnaturally regular? (no)
- [docs/LMC_CONTROL.md](docs/LMC_CONTROL.md): control field (LMC): astrometry, red clump, saturation.
- [docs/LMC_TIMESERIES.md](docs/LMC_TIMESERIES.md): LMC time series (216 visits): sensitivity by injection, no variable confirmed. Locator for the LMC: `locator/lmc.html`.
- [docs/DL_DETECTOR.md](docs/DL_DETECTOR.md): deep-learning detector vs classical baselines.
- Tests: `pytest tests`.

## Research
- [research/SELECTION.md](research/SELECTION.md): papers from the last 90 days relevant to the project, with PDF sizes.
- [research/papers.csv](research/papers.csv): all 190 collected papers (`python scripts/fetch_papers.py`).

## Credits and license
- Code: [MIT](LICENSE).
- Images: **NASA/STScI** (Roman mission). This project is independent and is **not affiliated with or endorsed by NASA or STScI**. The images are not versioned here; see the [NASA media usage guidelines](https://www.nasa.gov/nasa-brand-center/images-and-media/) and the [official first-images page](https://science.nasa.gov/mission/roman-space-telescope/first-images/) for the correct credit.

- Data: Roman WFI program 1054 products served by the **MAST** archive (STScI); **Gaia DR3** (ESA/Gaia/DPAC, used under the Gaia data policy, please acknowledge it when you use the cross-match). Nothing downloaded is redistributed in this repository (`data/` and `outputs/` are gitignored).
- Results here are exploratory and **not peer reviewed**; see the limits written in `docs/` (e.g. `docs/VALIDATION.md`, `docs/VARIABILITY.md`).

## Keywords
galactic center, Milky Way, Sagittarius A*, Roman Space Telescope, WFI, crowded field photometry, source detection, deblending, astronomy catalog, HiPS, astropy, photutils, open science
