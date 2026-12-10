# Existing tools to reuse

Check what each one solves before writing new code. (Links point to the official documentation; check versions before pinning dependencies.)

| Need | Tool | Notes |
|---|---|---|
| Reading images, WCS, tables | [astropy](https://www.astropy.org) | foundation for everything |
| Classical detection | [photutils](https://photutils.readthedocs.io) (DAOStarFinder, segmentation, PSF photometry), [SEP](https://sep.readthedocs.io) (SExtractor in Python) | quick baseline |
| Official Roman pipeline | [romancal](https://github.com/spacetelescope/romancal) | calibration and drizzle (reuses JWST code) |
| Roman PSF | STPSF ([docs](https://roman-docs.stsci.edu/simulation-tools-handbook-home/stpsf-for-roman)), [PSFSim](https://arxiv.org/abs/2609.28821) | needed for crowded-field photometry |
| Crowded-field photometry (in development) | tool from the program led by E. Schlafly (STScI) | [description](https://science.nasa.gov/mission/roman-space-telescope/a-next-generation-crowded-field-stellar-photometry-tool-for-roman/); keep an eye on it |
| Transients in crowded fields | [Dazzle](https://arxiv.org/abs/2412.06905) | difference imaging for Roman |
| Deep learning for detection/deblending | [DeepDISC](https://arxiv.org/abs/2610.10986), [Astro-RetinaNet](https://arxiv.org/abs/2603.00473) | adapt to the bulge/center |
| External catalogs | [astroquery](https://astroquery.readthedocs.io) (Gaia, SIMBAD, VizieR, MAST) | positional cross-matching |
| Web visualization | Aladin Lite / HiPS; ideas in [Pixel Clarity](https://arxiv.org/abs/2612.13605) | basis for the locator |

## Project focus (what does not exist yet)
An end-to-end workflow **specific to the Galactic Center**: detection in extremely crowded fields + extinction/dust + multi-wavelength cross-matching + a searchable locator.
