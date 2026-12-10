# Numerology battery in the Galactic Center

Script: `scripts/numerology.py` (outputs in `outputs/numerology/`). Multiband catalog v2, point sources, flags 0. Constants and quantities fixed in the script header **before** running: 58 tests.

## Tests
- **A** neighbor d2/d1 ratio; **B** pair separations (0.5–10"); **C** two colors; **D** F158 magnitude; **F** angle of the vector to the nearest neighbor (golden angle 137.508° etc.): constants φ, 1/φ, √2, √3, √5, e, π, 2π, integers, 10φ, 5π…
- **G** prime pixel columns (x_psf, y_psf) against random subsets of odd columns; **H** star counts per 10" cell in Fibonacci numbers.
- Peak test (A–D, F): z of the constant's bin against the running-median baseline; p = rank of |z| among the 120 neighboring bins, i.e. calibrated by the catalog's own real structure.
- Control: the same battery on 40 null catalogs (Poisson positions with the smoothed density + 0.45" detector exclusion, shuffled magnitudes and colors).

## Result
| | Real | 40 null catalogs |
|---|---:|---:|
| tests with p<0.05 (of 55 peak tests) | 2 | 2.3 ± 0.9 (1 to 5) |
| smallest p | 0.0165 (F158−F213 color at √2) | median 0.0165 |
| global p of the count / of the smallest p | 0.80 / 1.00 | |

The others: prime columns p=0.27 (x) and 0.84 (y); Fibonacci p=0.41. None of the 58 comes close to the Bonferroni threshold. **No numerological coincidence beyond what a random catalog produces.**

## Would the test have seen anything?
Positive control (inject a signal into the real catalog):
- 0.2% of the stars get a companion at φ = 1.618" in a random direction → peak at B(φ) with p=0.0083 (the minimum possible with 120 neighbors), and it stays that way up to 1%.
- 0.5% get a neighbor at 0.6" at the golden angle → F(137.508°) with p=0.0083.
- Limit of the battery: the golden angle **is only seen if the companion is the nearest neighbor** (at 2.3", the nearest one is rarely it: p=0.6, not detected at 1%). Test A (d2/d1 ratio at φ) was not validated with an injected signal.
- With 120 neighboring bins the smallest possible p is 0.0083, above the Bonferroni threshold of 0.0009: that is why the global decision uses the distribution of the smallest p in the null catalogs, not the threshold.

## Lesson
In 55 peak tests chance delivers 2 to 3 "coincidences" with p≈0.02–0.05, and the strongest in the real data (√2 in the F158−F213 color) is indistinguishable from the strongest in a shuffled catalog. Anyone who looks at constants without declaring in advance how many they searched, and without a null catalog, will find one.
