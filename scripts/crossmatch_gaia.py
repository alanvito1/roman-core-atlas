"""Cruza o catalogo L4 do Roman (MAST, *_cat.parquet) com o Gaia DR3 (corrigido de movimento proprio).

Mede: fracao de estrelas Gaia recuperadas, deslocamento astrometrico (Roman - Gaia) e significancia contra um
controle (Gaia deslocado por 3-10 arcsec). Saida: outputs/crossmatch/<skycell>_matches.csv + resumo no stdout.
Uso: python scripts/crossmatch_gaia.py <cat.parquet> [--radius 0.5]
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
    ap.add_argument("--epoch", type=float, default=2026.8, help="epoca das observacoes do Roman")
    a = ap.parse_args()
    c = pd.read_parquet(a.cat); name = os.path.basename(a.cat).replace("_cat.parquet", "")
    ra0, dec0 = c.ra.median(), c.dec.median()
    g = pd.read_csv(GAIA)
    box = 0.07
    g = g[(abs(g.dec - dec0) < box) & (abs((g.ra - ra0) * np.cos(np.radians(dec0))) < box)].copy()
    dt = a.epoch - 2016.0  # Gaia DR3 epoca 2016.0
    g["ra_e"] = g.ra + g.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(g.dec)) * dt
    g["dec_e"] = g.dec + g.pmdec.fillna(0) / 3.6e6 * dt
    # recorta ao poligono do skycell (caixa dos dados do Roman)
    m = (g.ra_e.between(c.ra.min(), c.ra.max())) & (g.dec_e.between(c.dec.min(), c.dec.max()))
    g = g[m].reset_index(drop=True)
    print(f"Roman: {len(c)} fontes | Gaia no skycell: {len(g)} (G<17)")
    R = to_xy(c.ra.to_numpy(), c.dec.to_numpy(), ra0, dec0); G = to_xy(g.ra_e.to_numpy(), g.dec_e.to_numpy(), ra0, dec0)
    tree = cKDTree(R)
    d, j = tree.query(G, distance_upper_bound=a.radius); ok = np.isfinite(d)
    print(f"Gaia com contraparte no Roman (<{a.radius}\"): {ok.sum()} / {len(g)} = {100*ok.mean():.1f}%")
    off = R[j[ok]] - G[ok]
    print(f"deslocamento medio Roman-Gaia: dRA*cosD={off[:,0].mean()*1e3:+.1f} mas, dDec={off[:,1].mean()*1e3:+.1f} mas; "
          f"mediana abs={np.median(np.hypot(*off.T))*1e3:.1f} mas")
    # controle: Gaia deslocado em direcoes/modulos aleatorios (3-10")
    rng = np.random.default_rng(1); nul = []
    for _ in range(50):
        ang = rng.uniform(0, 2 * np.pi); rr = rng.uniform(3, 10)
        nul.append(np.isfinite(tree.query(G + rr * np.array([np.cos(ang), np.sin(ang)]), distance_upper_bound=a.radius)[0]).sum())
    print(f"controle (Gaia deslocado 3-10\"): {np.mean(nul):.0f}+-{np.std(nul):.1f}  ->  real {ok.sum()}: {(ok.sum()-np.mean(nul))/max(np.std(nul),1):.0f} sigma")
    # completude do Roman vs magnitude G e vs tipo
    g["match"] = ok
    g["Gbin"] = pd.cut(g.phot_g_mean_mag, [8, 12, 14, 15, 16, 17])
    print("fracao recuperada por G:\n", g.groupby("Gbin", observed=True).match.agg(["mean", "size"]).round(3).to_string())
    mt = c.iloc[j[ok]].reset_index(drop=True)
    out = pd.DataFrame(dict(source_id=g.source_id[ok].to_numpy(), G=g.phot_g_mean_mag[ok].to_numpy(), bp_rp=g.bp_rp[ok].to_numpy(),
                            d_ra_mas=off[:, 0] * 1e3, d_dec_mas=off[:, 1] * 1e3, roman_abmag=mt.kron_abmag.to_numpy(),
                            roman_psf_flux=mt.psf_flux.to_numpy(), roman_ra=mt.ra.to_numpy(), roman_dec=mt.dec.to_numpy()))
    os.makedirs("outputs/crossmatch", exist_ok=True); out.to_csv(f"outputs/crossmatch/{name}_matches.csv", index=False)
    print("Roman sem contraparte Gaia (G<17):", int((~np.isin(np.arange(len(c)), j[ok])).sum()), "de", len(c))


if __name__ == "__main__":
    main()
