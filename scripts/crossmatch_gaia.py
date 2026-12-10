"""Cross-match the Roman L4 catalog (MAST, *_cat.parquet) with Gaia DR3 (proper-motion corrected).

Measures: fraction of Gaia stars recovered, astrometric offset (Roman - Gaia) and significance against a
control (Gaia shifted by 3-10 arcsec). Output: outputs/crossmatch/<skycell>_matches.csv + summary on stdout.
Usage: python scripts/crossmatch_gaia.py <cat.parquet> [--radius 0.5]
"""
import argparse, os
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree

GAIA = "data/gaia/gaia_dr3_gc.csv"


def to_xy(ra, dec, ra0, dec0):
    return np.column_stack([(ra - ra0) * np.cos(np.radians(dec0)) * 3600, (dec - dec0) * 3600])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cat"); ap.add_argument("--radius", type=float, default=0.5)
    ap.add_argument("--epoch", type=float, default=2026.8, help="epoch of the Roman observations")
    a = ap.parse_args()
    c = pd.read_parquet(a.cat); name = os.path.basename(a.cat).replace("_cat.parquet", "")
    ra0, dec0 = c.ra.median(), c.dec.median()
    g = pd.read_csv(GAIA)
    box = 0.07
    g = g[(abs(g.dec - dec0) < box) & (abs((g.ra - ra0) * np.cos(np.radians(dec0))) < box)].copy()
    dt = a.epoch - 2016.0  # Gaia DR3 epoch 2016.0
    g["ra_e"] = g.ra + g.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(g.dec)) * dt
    g["dec_e"] = g.dec + g.pmdec.fillna(0) / 3.6e6 * dt
    # clip to the skycell polygon (bounding box of the Roman data)
    m = (g.ra_e.between(c.ra.min(), c.ra.max())) & (g.dec_e.between(c.dec.min(), c.dec.max()))
    g = g[m].reset_index(drop=True)
    print(f"Roman: {len(c)} sources | Gaia in skycell: {len(g)} (G<17)")
    R = to_xy(c.ra.to_numpy(), c.dec.to_numpy(), ra0, dec0); G = to_xy(g.ra_e.to_numpy(), g.dec_e.to_numpy(), ra0, dec0)
    tree = cKDTree(R)
    d, j = tree.query(G, distance_upper_bound=a.radius); ok = np.isfinite(d)
    print(f"Gaia with Roman counterpart (<{a.radius}\"): {ok.sum()} / {len(g)} = {100*ok.mean():.1f}%")
    off = R[j[ok]] - G[ok]
    print(f"mean Roman-Gaia offset: dRA*cosD={off[:,0].mean()*1e3:+.1f} mas, dDec={off[:,1].mean()*1e3:+.1f} mas; "
          f"median abs={np.median(np.hypot(*off.T))*1e3:.1f} mas")
    # control: Gaia shifted by random directions/magnitudes (3-10")
    rng = np.random.default_rng(1); null = []
    for _ in range(50):
        ang = rng.uniform(0, 2 * np.pi); rr = rng.uniform(3, 10)
        null.append(np.isfinite(tree.query(G + rr * np.array([np.cos(ang), np.sin(ang)]), distance_upper_bound=a.radius)[0]).sum())
    print(f"control (Gaia shifted 3-10\"): {np.mean(null):.0f}+-{np.std(null):.1f}  ->  actual {ok.sum()}: {(ok.sum()-np.mean(null))/max(np.std(null),1):.0f} sigma")
    # Roman completeness vs G magnitude and vs type
    g["match"] = ok
    g["Gbin"] = pd.cut(g.phot_g_mean_mag, [8, 12, 14, 15, 16, 17])
    print("fraction recovered by G:\n", g.groupby("Gbin", observed=True).match.agg(["mean", "size"]).round(3).to_string())
    mt = c.iloc[j[ok]].reset_index(drop=True)
    out = pd.DataFrame(dict(source_id=g.source_id[ok].to_numpy(), G=g.phot_g_mean_mag[ok].to_numpy(), bp_rp=g.bp_rp[ok].to_numpy(),
                            d_ra_mas=off[:, 0] * 1e3, d_dec_mas=off[:, 1] * 1e3, roman_abmag=mt.kron_abmag.to_numpy(),
                            roman_psf_flux=mt.psf_flux.to_numpy(), roman_ra=mt.ra.to_numpy(), roman_dec=mt.dec.to_numpy()))
    os.makedirs("outputs/crossmatch", exist_ok=True); out.to_csv(f"outputs/crossmatch/{name}_matches.csv", index=False)
    print("Roman without Gaia counterpart (G<17):", int((~np.isin(np.arange(len(c)), j[ok])).sum()), "of", len(c))


if __name__ == "__main__":
    main()
