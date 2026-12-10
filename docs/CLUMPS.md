# Are the small "clumps" of bright stars unnaturally regular?

In the locator, with a magnitude limit applied, small isolated groups of bright sources stand out in dark (high-extinction) areas; some look strangely asymmetric or ordered. This page tests it. Script: `scripts/clump_regularity.py`. Outputs: `outputs/clumps/clumps.csv`, `docs/img/clumps_top.png`; the 20 most regular are marked in `locator/index.html` (layer **most regular clumps** + "jump to clump" menu).

## Method

1. Clumps: friends-of-friends groups of **6–25 sources** with link length 0.5× the local mean spacing (90″ tiles, so the density gradient toward Sgr A* is handled), for F158 ≤ 17 and ≤ 18.5 (quality = 0).
2. Five scale-free regularity metrics per clump (lower = more regular): mirror symmetry, k-fold rotational symmetry (k=2–6), collinearity, ring (circle fit), evenly spaced neighbours.
3. Null: the **same selection** (same tile, same N, same link length, homogeneous Poisson points) repeated 30 times per tile, so groups that are regular only because the clump finder builds chains are not counted as discoveries. p-value of a clump = fraction of null clumps of similar N whose best metric is at least as regular.

A first version with a uniform-disc null found an "excess" of collinear clumps (21 with p<0.05 against 6 expected). That was an artifact: friends-of-friends linking produces chains. The selection-matched null removed it.

## Result

- 668 clumps tested. **p<0.05: 18 (33 expected by chance); p<0.01: 6 (6.7 expected); Bonferroni-significant: 0.**
- The most regular one (#1, N=6, evenly spaced, RA 266.4117, Dec −29.0491) has p = 0.0008, i.e. 0.56 after correcting for 668 trials. Not significant.
- If anything the real groups are *less* regular than random ones (18 < 33 expected): real stars cluster and align with dust lanes, they do not form lattices.

So **none of the clumps is an unnatural arrangement**. The visual asymmetry is what random points of small N look like: the human eye over-reads order in groups of 6–10 points. The ranked list is a list of the *least random-looking* groups, not of anomalies; the locator labels it that way.

Caveats: the null is homogeneous Poisson (real fields cluster and have dust holes); only 2D positions are used (distances along the line of sight are unknown, so bound groups and chance projections are indistinguishable); the metrics are my choice and other geometric patterns are not tested.
