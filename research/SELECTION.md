# Paper selection (last 90 days, arXiv)

Generated from [papers.csv](papers.csv) (`scripts/fetch_papers.py`). Total collected: 190 papers, ~800 MB of PDFs; below are only those that matter to the project.

> **Honest warning:** the proof of the Riemann hypothesis cited above is a Lean formalization announced on Nov 20, 2026, still without peer review and disputed by at least one author. It has **no direct application** to mapping the Galactic Center. The useful mathematics here is statistics/ML (Bayesian inference, deblending, data topology), not number theory.


## A. Reference data to cross-match with Roman (catalogs, kinematics, other wavelengths)

| arXiv | PDF (MB) | Title | Why |
|---|---:|---|---|
| [2612.00156](https://arxiv.org/abs/2612.00156v1) | 4.19 | The Deep Euclid Bulge Survey: 150 million stars, the IMF across the bulge, and the discovery of wide binaries | Catalog of 150 M bulge stars (Euclid): cross-validation of counts and IMF |
| [2611.24110](https://arxiv.org/abs/2611.24110v2) | 2.07 | Multi-epoch imaging observations of the Galactic Center with NIRCam and MIRI | Multi-epoch NIRCam/MIRI images of the Galactic Center: compare morphology and variability |
| [2611.26961](https://arxiv.org/abs/2611.26961v1) | 29.58 | High-precision proper motions toward the Galactic bulge Baade's window from a decade of DECam observations | Proper motions in the bulge (Baade's window, ~10 years of HST): reference kinematics |
| [2611.40357](https://arxiv.org/abs/2611.40357v1) | 13.35 | The Chandra Legacy Survey of the Central 4$^\circ$ $\times$ 6$^\circ$ around Sgr A*. I. WavLEX Source Detectio | Chandra 4°×6° survey around Sgr A*: X-ray counterparts |
| [2611.37794](https://arxiv.org/abs/2611.37794v1) | 3.14 | The Pristine Inner Galaxy Survey (PIGS) XII: Photometric data release and follow-up strategy for 4MOST | Pristine Inner Galaxy Survey: photometry and metallicity of the inner bulge |
| [2611.17410](https://arxiv.org/abs/2611.17410v1) | 2.08 | Astrometric microlensing by isolated black holes in the Roman Galactic Bulge Time Domain Survey | Astrometric microlensing in the Roman bulge survey (GBTDS) |
| [2609.28821](https://arxiv.org/abs/2609.28821v1) | 12.57 | PSFSim: PhySics First Simulations for the Point Spread Function of the Roman Space Telescope | PSFSim: Roman PSF (essential for crowded-field photometry) |

## B. Detection/ML methods for crowded fields (what to adapt to the Galactic Center)

| arXiv | PDF (MB) | Title | Why |
|---|---:|---|---|
| [2610.10986](https://arxiv.org/abs/2610.10986v1) | 36.92 | DeepDISC on LSST Data Preview 1: Scene-Level Detection, Deblending, and Star/Galaxy Classification in the ECDF | DeepDISC: detection, deblending and classification in a single step (LSST); base model |
| [2611.31204](https://arxiv.org/abs/2611.31204v1) | 14.29 | JAISP: A Joint Rubin-Euclid Foundation Model for Cross-Instrument Source Detection and Astrometry | JAISP: Rubin+Euclid foundation model for cross-instrument detection |
| [2610.02613](https://arxiv.org/abs/2610.02613v1) | 17.9 | Do Astronomical Foundation Models Know When They Will Fail? | Do astronomical foundation models know when they fail? (confidence calibration) |
| [2610.29868](https://arxiv.org/abs/2610.29868v1) | 26.03 | Evaluating Zero-Shot Anomaly Detection for Identifying Unusual Galaxy Morphologies in CEERS and NGDEEP | Zero-shot anomaly detection (unusual morphologies) — basis for "what is strange at the center" |
| [2612.04300](https://arxiv.org/abs/2612.04300v1) | 1.39 | BinML: Detectability-Conditioned Anomaly Triage for Synthetic Roman-like Partial Light Curves | BinML: anomaly triage on Roman-like light curves |
| [2611.26057](https://arxiv.org/abs/2611.26057v1) | 2.96 | SlotFlow-GB: A Neural Framework for Trans-Dimensional Inference of Overlapping Galactic Binaries | SlotFlow-GB: trans-dimensional inference of overlapping signals (idea for blended sources) |
| [2609.38326](https://arxiv.org/abs/2609.38326v1) | 9.74 | Learning Gaia: A Generative Model Trained on the Gaia Data Release 3 Source Catalog | Generative model trained on the Gaia DR3 catalog |
| [2611.31088](https://arxiv.org/abs/2611.31088v1) | 2.58 | MAASAI: A Tool-Augmented Multi-Agent System for Astronomical Data Analysis | MAASAI: multi-agent system for astronomical data analysis |

## C. Tools and visualization

| arXiv | PDF (MB) | Title | Why |
|---|---:|---|---|
| [2612.13605](https://arxiv.org/abs/2612.13605v1) | 8.15 | Pixel Clarity: Exploring, Coloring and Sharing Large Astronomical Images in the Cloud, Shown with Nancy Grace  | Pixel Clarity: exploring/colorizing/sharing giant astronomical images in the cloud (uses Roman images) |
| [2611.24937](https://arxiv.org/abs/2611.24937v1) | 0.95 | LEMUR: A Searchable Web Archive of Deep Chandra Images of Galaxies and Galaxy Clusters | LEMUR: searchable web archive (example of an image portal) |

## D. Mathematics: what is actually applicable (and context on Riemann)

| arXiv | PDF (MB) | Title | Why |
|---|---:|---|---|
| [2609.36092](https://arxiv.org/abs/2609.36092v2) | 1.4 | Constraining reionization with persistent homology: a novel summary statistic for wide-field Lyman-$α$ emitter | Persistent homology as a summary statistic in wide fields: candidate for describing structure/filaments |
| [2612.01141](https://arxiv.org/abs/2612.01141v1) | 2.54 | LAIF: Autoresearch for the Rest of Us. A Framework for Open Computational Problems, with its Results of Octobe | LAIF: "autoresearch" framework for open computational problems (workflow) |
| [2610.40382](https://arxiv.org/abs/2610.40382v1) | 2.19 | Beyond Selected Breakthroughs: Evaluating Language Models on Randomly Sampled Mathematical Conjectures | Evaluation of LLMs on randomly sampled math problems (calibrates expectations about "AI solves everything") |
| [2612.09198](https://arxiv.org/abs/2612.09198v1) | 0.8 | The Alpöge-Claude proof of the Riemann hypothesis | Alpöge-Claude proof of the Riemann hypothesis (Lean): context |
| [2612.08225](https://arxiv.org/abs/2612.08225v1) | 0.46 | The Riemann Proof Atlas: organising a distributed human audit of a Lean 4 development that targets Mathlib's R | Riemann Proof Atlas: distributed human audit of the Lean proof |
| [2611.37492](https://arxiv.org/abs/2611.37492v1) | 0.48 | Does a Trivially True Predicate Invalidate a Kernel-Checked Proof? An Independent Build and Dependency Audit o | Independent audit of the proof (objection about a trivially true predicate) |

**Total of the selected papers: 196 MB** (23 papers). Outside the window, but essential: [Astro-RetinaNet, arXiv:2603.00473](https://arxiv.org/abs/2603.00473) (detector for blended stars, Galactic bulge).
