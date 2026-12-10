# Out of the box: random matrices (Riemann/GUE) and Benford in the Galactic Center

Script: `scripts/out_of_the_box.py` (output in `outputs/out_of_the_box/`). Multiband catalog v2 (PSF positions), point sources, flags 0. Exploratory: the hypothesis is tongue-in-cheek, the controls are serious, and the expected result was null.

## Origin of the idea
The Riemann papers collected (`research/papers.csv`) repeat that the zeros of the zeta function have GUE spacings (Montgomery–Odlyzko), the same statistics as the eigenvalues of random matrices. The 2D analogue is the Ginibre ensemble: points that repel each other. And one of the papers deals with leading digits of primes (Benford). Question: does the Galactic Center star field have eigenvalue-like repulsion? And do the fluxes follow Benford?

## E1. Complex spacing ratio (independent of local density)
For each star, z = (p_neighbor1 − p)/(p_neighbor2 − p) with positions as complex numbers. Reference values simulated here: 2D Poisson ⟨r⟩ = 0.668, ⟨cos θ⟩ = 0.00; Ginibre ⟨r⟩ = 0.743, ⟨cos θ⟩ = −0.22. Null: Poisson with the smoothed density of the patch itself, with and without a hard exclusion of 0.45" (the detector does not separate pairs closer than that).

| Sample | n | ⟨r⟩ obs | ⟨cos⟩ obs | ⟨r⟩ Poisson | z (vs Poisson) | ⟨r⟩ Poisson+exclusion | z (vs exclusion) |
|---|---:|---:|---:|---:|---:|---:|---:|
| AB<16.5 | 7,168 | 0.653 | +0.042 | 0.667 | −4.3 | 0.675 | −6.4 |
| AB<17.5 | 18,862 | 0.668 | +0.036 | 0.666 | +1.1 | 0.684 | −7.1 |
| AB<18.5 | 43,341 | 0.673 | +0.026 | 0.667 | +5.1 | 0.699 | −25 |
| AB<19.5 | 75,285 | 0.679 | −0.003 | 0.667 | +11.6 | 0.716 | −41 |
| AB<21 | 110,127 | 0.692 | −0.037 | 0.667 | +32 | 0.730 | −60 |

**Reading:** no sample comes close to Ginibre (0.743 / −0.22). The "repulsion" that shows up in the faint samples (⟨r⟩ above Poisson) is the detector exclusion, and it is much **smaller** than a hard 0.45" exclusion would produce: real stars cluster on top of it. The bright sample (AB<16.5, typical neighbor at 2.5", little affected by the exclusion) shows the opposite of repulsion: ⟨r⟩ < Poisson and ⟨cos⟩ > 0, i.e. clustering at ~2" (consistent with ξ > 0 from [step 1](WIDE_BINARIES.md)). There is no hidden eigenvalue structure.

## E2. Benford's law in the fluxes
Flux = 10^(−0.4·AB). Whole sample per filter: **Nigrini MAD 0.0035 to 0.0051 in F129, F158, F184 and F213** ("close" conformity is MAD < 0.006), 0.0067–0.0097 in F062/F087/F106 (shallower). Why it is not magic:
- It does not depend on the unit: shifting the zero point by up to 2.5 mag (a factor of 10) leaves the MAD at 0.0035–0.0053 in all filters.
- But **a complete star count would not follow Benford**: with the measured slope (N(>F) ∝ F^−0.88, AB 15–18) the first digit 1 would appear in 0.53 of the cases (simulation: 0.528), not 0.30. The catalog's conformity comes from the wide, smooth distribution in log-flux formed by the counts rising up to the completeness limit and falling afterwards. It is a consequence of depth, not a law.
- Magnitude cuts depart from Benford (d1 from 0.17 to 0.53) because they start and end in the middle of a decade: they are not valid as a test.
- **Practical use:** the MAD grows in the shallow filters (F062, F087: a few thousand sources, short log range). It works as a cheap thermometer of a catalog's depth/completeness, nothing more.

## Conclusion
Both tests come out null for "hidden mathematics" and leave two useful tools: the complex spacing ratio as a clustering/repulsion diagnostic that does not depend on density (with a detector-exclusion null), and the Benford MAD as a fingerprint of depth.
