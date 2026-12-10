# Secrets and curiosities of the field we mapped

Facts tied to what is actually in our 4-skycell patch (≈8′×10′ around Sgr A*). "Ours" = measured in this repository; "literature" = from the cited papers and not re-derived here.

## Scale

- At the distance of the Galactic Center (8.28 kpc, [GRAVITY](https://arxiv.org/pdf/2211.07008)), 1′ is 2.4 pc, so the patch is about **19 × 24 pc (≈60 × 80 light-years)**. The first-light mosaic (3.4° × 3.35°) spans ~1,600 light-years.
- Ours: 169,560 catalog sources in the patch, i.e. **~2,000 per square arcminute** on average and ~1.4 per square arcsecond in the inner 10″ (3.4× the density at 200–300″).

## The black hole you cannot see

- Sgr A* weighs about **4.3 million Suns** and S2 orbits it in **16.05 years**, passing at ~120 AU and ~7,700 km/s ([GRAVITY 2020](https://arxiv.org/pdf/2004.07187)).
- Ours: there is no Roman source at its position that is the black hole. The nearest catalog entry is 0.26″ away (F158 = 12.9, a cluster star). In quiescence Sgr A* is invisible at 1.6–2.1 µm.

## A cluster that should not exist

- The central parsec holds a young cluster of massive stars, about **4–6 million years old**, inside a much older nuclear star cluster. A black hole's tides should make star formation there hard: the "paradox of youth" ([Lu et al.](https://arxiv.org/abs/0810.0391)).
- Ours: SIMBAD lists 44 Wolf-Rayet/Ofpe entries in the patch (GCIRS 16C, 16NW, 16SW, 13E, 29N…). They are bright and crowded: most are **saturated or mismatched in our catalog** (see [KNOWN_OBJECTS_AUDIT.md](KNOWN_OBJECTS_AUDIT.md)), so the most famous stars of the field are exactly the ones this first catalog does not measure well.

## Looking through 30 magnitudes of dust

- Toward the center A_V ≳ 30 mag and A_Ks ≳ 2.5 mag; the near-infrared extinction law is a power law with index ≈2.3 ([Nogueras-Lara et al. 2018](https://arxiv.org/abs/1709.09094)). 30 magnitudes of visual extinction means only ~1 photon in 10^12 gets through.
- Ours: **only 3.4% of our sources are detected in F062 and 6.4% in F087**, against much higher fractions at 1.6–2.1 µm. Gaia (optical) sees 610,633 sources (G<17) in 2.4°, but **6,080 Roman sources have no Gaia counterpart** for the same reason: they are hidden at optical wavelengths.
- Ours: the median F158−F213 colour is 2.1 within 30″ of Sgr A* and 1.6 beyond 2′.

## Stars that give themselves away by colour

Dusty, mass-losing AGB stars shine through their own cocoons and are much redder than their neighbours (ours, F158−F213 excess over the local median): **OH/IR stars +2.2 mag, Miras +1.2, long-period variables +0.65**, generic stars 0. The reddest OH/IR star we match is OH 000.030−00.026 (F158−F213 = 4.0). Details and caveats in [KNOWN_OBJECTS_AUDIT.md](KNOWN_OBJECTS_AUDIT.md); figure `docs/img/simbad_colors.png`.

## The sky is full of X-rays

SIMBAD has **1,655 X-ray sources** in the patch (the Chandra Galactic Center surveys), more than half the number of stars it names. Only ~11% have a Roman source within 0.2″ (X-ray positions are uncertain by ≥0.5″); matching them by position alone would give many false counterparts. They are an obvious next target for a proper probabilistic cross-match.

## The "dust web" that Herschel does not confirm

We found a web-like pattern in the reddening map, but comparing with Herschel Hi-GAL dust column density gave **Spearman −0.22 versus a null of −0.07 ± 0.13**: no positive correlation ([VALIDATION.md](VALIDATION.md)). Stars survive only where the dust is thin, so near-infrared colours cannot see the densest lanes.

## Where the instrument gets in the way

Ours, 20 repeated exposures: the forced-photometry scatter floor is ~1.9–3% against a 0.4–0.7% photon limit, and the "variable" candidates are pixel-phase systematics of the dither pattern, not stars ([VARIABILITY.md](VARIABILITY.md)). Honest negative results are part of the map.
