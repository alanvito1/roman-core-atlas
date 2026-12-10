# Control field: the Large Magellanic Cloud (MAST program 1006)

The Galactic Center is the hardest field (extreme extinction, crowding, saturation), so a result there cannot tell "field problem" from "method problem". The LMC has little foreground dust and abundant ground truth, so the same checks were run there. Scripts: `scripts/fetch_lmc.py`, `scripts/fetch_gaia.py --ra 80.80 --dec -69.74 --radius 0.4 --gmax 19`, `scripts/lmc_validate.py`. Figure: `docs/img/lmc_validation.png`.

**Data:** program 1006 (CAR-138, WFI photometric and astrometric performance), skycells `082m68x57y29`, `x57y30`, `x58y29`, `x58y30`, **one L4 visit per skycell and filter** (32 catalogs, 844,728 rows, all 8 filters, ~0.05 deg² in total, MAST Nov 9–10, 2026). The program has ~2,100 skycell products (many more visits per filter); only one visit was used here. Gaia DR3: 220,075 sources with G<19 within 0.4°.

## Results

| Check | Result | GC for comparison |
|---|---|---|
| Astrometry vs Gaia DR3 (G<18.5, proper motions propagated to Nov 2026) | mean offsets ≤6 mas; **robust scatter 10–16 mas** in all 8 filters, ~2,700 stars per filter | ~30 mas, 1 skycell (Gaia in the GC has worse PMs and fewer stars) |
| Multi-filter completeness | **98%** of F158 sources also found in F062, F087, F106, F129, F146; 78% in F184 and F213 | 65% in F213 over the GC patch |
| Red-clump magnitude (AB), observed vs expected from the literature | F158 18.64 vs ~18.42 (+0.22); F184 18.72 vs ~18.60 (+0.12); F213 19.00 vs ~18.77 (+0.23) | not applicable |
| Saturation knee, F087(AB)−G | flat (−0.4 to −0.1) for G=16–19; **departs from G<15.5** (+1.0 at G=14–15, +2.0 at 13–14) | catalog limits F158≈12.4, F213≈11.5 |

Expected clump values come from H=17.03 ([Laney et al. 2012](https://arxiv.org/pdf/1109.4800), from Koerwer 2009) and K_s≈16.9 ([Alves et al. 2007](https://arxiv.org/pdf/1109.4800), dereddened), converted to AB with H_AB−H_Vega≈1.39 and K_AB−K_Vega≈1.85. The observed clump is the peak of a luminosity function (0.04-mag bins, 17.5–20), so a bias of ~0.1–0.2 mag is expected; the value is therefore only approximate.

## What this says about the Galactic Center results

1. **Saturation is the instrument/catalog, not the field.** The same knee appears in the LMC (G≈15.5 in F087; brightest entries F158=12.8, F213=13.7). The GC conclusion that the brightest named stars are lost or mismatched stands, and it is not caused by dust or crowding.
2. **Astrometry is good in an easy field (~12 mas)**; the 30 mas we quote for the GC is limited by the field and by Gaia, not by the Roman catalogs.
3. **The F158/F213 magnitudes may carry a small offset (~+0.2 mag fainter)** for the red clump, similar in both bands. This is within what the peak-finding method can produce, so it is flagged, not corrected. It does not affect the F158−F213 colour (both shift together).
4. F184 and F213 recover fewer sources (78%) than the shorter bands (98%) even in a sparse field, so a lower F213 coverage in the GC is partly a property of those filters (lower resolution/depth), not only of crowding.

## Limits

- One visit per filter and skycell; no time-series analysis (the 2,000+ other products would allow repeatability and variability tests).
- Only L4 catalogs were used (`kron_abmag`), no image-level tests (the L2/L3 images were not downloaded), so the deep-learning detector was **not** tested here.
- Gaia matches in the LMC reach only G<19, so faint-end photometry is not validated.
- Red-clump expectations use values from the cited papers and a crude AB conversion; the LMC extinction was not corrected (A_H, A_K≈0.03–0.05).

Reproduce: `python scripts/fetch_lmc.py`, then the Gaia command above, then `python scripts/lmc_validate.py`.
