# Deep-learning detector for the crowded field (first version)

Script: `scripts/dl_detector.py` (PyTorch, CPU). Figure: `docs/img/dl_detector.png`. Table: `outputs/dl/recall_table.csv`.

## What was done

- **Model:** small U-Net (3 levels, 24 base channels, ~0.27 M parameters) that outputs a heat map of source centres from the background-subtracted L2 image divided by a local noise map, plus the bad-pixel mask (saturated cores are masked, so the net learns "hole = bright star").
- **Training:** one F146 exposure (`r0105402002001002006_0001`), columns x<3,300 only. Labels: the 108,511 sources of the forced-photometry master list with S/N>5, plus synthetic stars injected with the empirical ePSF (S/N log-uniform 3–60, 0–19 per 64×64 tile). 2,000 steps, 27 minutes on CPU.
- **Test:** the **held-out strip x≥3,300** (788×4,088 px) of the same exposure, ePSF built without it. 3,500+ stars of known S/N injected (≥10 px apart); an injected star is recovered if a detection lies within 1.5 px.
- **Baselines:** (a) matched filter with the ePSF (the optimal linear detector), (b) photutils `DAOStarFinder`. Operating points are chosen so that the number of unmatched detections is as close as possible to the matched filter at S/N>5.
- **S/N definition:** relative to the **local robust pixel scatter** (32×32 block MAD), not the pipeline error image, because in this field the pixel scatter is ~14× the pipeline error (confusion noise from unresolved stars).

## Result: recall of injected stars (unmatched detections: CNN 12,569; matched filter 15,499; DAO 9,274)

| subset | method | S/N 3–5 | 5–7 | 7–10 | 10–20 | 20–60 |
|---|---|---|---|---|---|---|
| all | **CNN** | 0.11 | 0.26 | 0.57 | **0.90** | **0.99** |
| all | matched filter | 0.15 | 0.36 | 0.52 | 0.73 | 0.86 |
| all | DAOStarFinder | 0.16 | 0.25 | 0.35 | 0.53 | 0.75 |
| crowded (real star <4 px) | **CNN** | 0.18 | **0.38** | **0.50** | **0.77** | **0.94** |
| crowded | matched filter | 0.12 | 0.20 | 0.17 | 0.26 | 0.52 |
| crowded | DAOStarFinder | 0.09 | 0.20 | 0.17 | 0.20 | 0.41 |
| isolated (>8 px) | CNN | 0.10 | 0.23 | 0.58 | 0.90 | 1.00 |
| isolated | **matched filter** | 0.21 | **0.45** | **0.77** | 0.94 | 1.00 |

**Reading:** the CNN is much better where it matters here, in blends: for stars within 4 px of a real one it recovers 77% vs 26% (matched filter) at S/N 10–20, with fewer unmatched detections. For isolated faint stars (S/N<10) the matched filter is better, as expected for a linear optimal detector in Gaussian noise. A hybrid (matched filter for isolated candidates, CNN for blends) is the natural next step.

## Limits (read before quoting)

- **One exposure, one held-out strip.** No other exposure or field was tested; the strip shares the exposure's noise and PSF with the training region.
- **Pseudo-labels** come from the forced-photometry list, which itself was seeded by the L4 catalog; the CNN may learn that pipeline's habits. The injection test is independent of that, but "unmatched detections" mix true faint stars (not in the S/N>5 list) with spurious ones, equally for all methods.
- **Injection into a real image** adds the star signal but not its photon noise.
- The operating points are not exactly equal (the CNN has ~19% fewer unmatched detections than the matched filter, so the comparison is slightly conservative for the CNN, but the DAO point has fewer still).
- Not run on the L4 catalog images or other filters; no photometric accuracy or position accuracy tested (detection only).

Reproduce: `python scripts/dl_detector.py --steps 2000 --ninj 4000` (needs `torch`, CPU build is enough; the exposures under `data/mast_l2/` and the forced-photometry outputs).
