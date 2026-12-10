"""Cross-match the Roman v1 catalog with SIMBAD (named objects) and audit the colours.
Outputs: outputs/crossmatch/simbad_matches.csv, simbad_audit.txt"""
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
cat = pd.read_parquet("outputs/catalog/release/gc_roman_v1.parquet")
sim = pd.read_csv("data/simbad/simbad_patch.csv").drop_duplicates("oid")
# keep only SIMBAD objects inside the footprint of the catalog (convex-ish box + margin)
m = ((sim.ra.between(cat.ra.min(), cat.ra.max())) & (sim.dec.between(cat.dec.min(), cat.dec.max())))
sim = sim[m].reset_index(drop=True)
# epoch: SIMBAD J2000 (Gaia-based when available); Roman 2026.8 -> allow pm
c1 = SkyCoord(cat.ra.values*u.deg, cat.dec.values*u.deg)
c2 = SkyCoord(sim.ra.values*u.deg, sim.dec.values*u.deg)
idx, sep, _ = c2.match_to_catalog_sky(c1)
sim["roman_id"] = cat.id.values[idx]; sim["sep_arcsec"] = sep.arcsec
nn2 = c1.match_to_catalog_sky(c1, nthneighbor=2)[1].arcsec
for col in ["ab_f158","ab_f213","col_f158_f213","col_f129_f184","quality","psf_gof","sharpness","nn_distance","warning_flags","gaia_G"]:
    sim["r_"+col] = cat[col].values[idx]
sim["roman_density_arcsec2"] = np.nan
sim.to_csv("outputs/crossmatch/simbad_matches.csv", index=False)
out = []
P = out.append
P(f"SIMBAD objects inside footprint: {len(sim)}; Roman sources: {len(cat)}")
for r in (0.1, 0.2, 0.5, 1.0):
    P(f"  matched within {r}\": {(sim.sep_arcsec<r).sum()} ({(sim.sep_arcsec<r).mean()*100:.1f}%)")
# chance-match expectation: shift SIMBAD by +20" in Dec and rematch
c2s = SkyCoord(sim.ra.values*u.deg, (sim.dec.values+20/3600)*u.deg)
sh = c2s.match_to_catalog_sky(c1)[1].arcsec
P(f"  chance rate (20\" shift) within 0.2\": {(sh<0.2).mean()*100:.1f}%  0.5\": {(sh<0.5).mean()*100:.1f}%")
P("\nBy SIMBAD type (n, matched<0.2\", median sep mas):")
g = sim.groupby("otype").agg(n=("oid","size"), hit=("sep_arcsec", lambda s: (s<0.2).mean()*100), sep=("sep_arcsec", lambda s: s.median()*1000)).sort_values("n", ascending=False)
P(g.head(20).round(1).to_string())
# colour audit for matched stars: K-band consistency (SIMBAD K vs Roman F213 AB)
mm = sim[(sim.sep_arcsec<0.2)&sim.K.notna()&sim.r_ab_f213.notna()].copy()
mm["dK"] = mm.r_ab_f213 - mm.K   # AB-Vega offset for Ks ~ +1.85 ; F213 ~ K
P(f"\nK(SIMBAD, Vega) vs F213 (AB): n={len(mm)}  median F213-K = {mm.dK.median():.2f}  MAD={1.4826*np.median(abs(mm.dK-mm.dK.median())):.2f}")
bright = mm[mm.K<9]; P(f"  K<9 (saturation regime): n={len(bright)} median F213-K={bright.dK.median():.2f}")
faint = mm[mm.K>12]; P(f"  K>12: n={len(faint)} median F213-K={faint.dK.median():.2f}")
open("outputs/crossmatch/simbad_audit.txt","w").write("\n".join(out)); print("\n".join(out))
