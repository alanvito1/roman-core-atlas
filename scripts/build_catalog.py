"""Monta o catalogo v0 do Centro Galactico a partir dos *_cat.parquet L4 do MAST (um filtro) + cruzamento com Gaia DR3.

- junta os skycells, ignora visitas parciais (< --min-rows fontes), remove duplicatas na sobreposicao (--dedup arcsec)
- adiciona l, b, id estavel (roman_gc_f158_<n>) e source_id do Gaia (raio --radius, PM corrigido para 2026,8)
Saidas: outputs/catalog/gc_<filtro>_v0.parquet e .csv.gz. Uso: python scripts/build_catalog.py [--filter f158]
"""
import argparse, glob, os
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree

COLS = ["ra", "dec", "psf_flux", "psf_flux_err", "kron_abmag", "kron_abmag_err", "det_significance", "sharpness",
        "roundness1", "is_extended", "fwhm", "dust_ebv", "psf_gof", "warning_flags", "image_flags", "nn_distance"]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--filter", default="f158"); ap.add_argument("--min-rows", type=int, default=5000)
    ap.add_argument("--dedup", type=float, default=0.05); ap.add_argument("--radius", type=float, default=0.15)
    a = ap.parse_args()
    parts = []
    for f in sorted(glob.glob(f"data/mast/mastDownload/roman/*_{a.filter}/*_cat.parquet")):
        c = pd.read_parquet(f)
        if len(c) < a.min_rows:
            print("ignorado (parcial):", os.path.basename(f), len(c)); continue
        c = c[COLS].copy(); c["skycell"] = os.path.basename(f).split("_")[4]; parts.append(c)
    d = pd.concat(parts, ignore_index=True); n0 = len(d)
    ra0, dec0 = d.ra.median(), d.dec.median(); k = np.cos(np.radians(dec0))
    xy = np.column_stack([(d.ra - ra0) * k * 3600, (d.dec - dec0) * 3600])
    pairs = cKDTree(xy).query_pairs(a.dedup, output_type="ndarray")
    drop = np.unique(pairs[:, 1]) if len(pairs) else np.array([], int)  # mantem a primeira ocorrencia
    d = d.drop(index=drop).reset_index(drop=True)
    print(f"skycells: {len(parts)} | fontes {n0} -> {len(d)} apos remover {len(drop)} duplicatas na sobreposicao")
    gc = SkyCoord(d.ra.to_numpy() * u.deg, d.dec.to_numpy() * u.deg).galactic
    d["l"], d["b"] = gc.l.deg, gc.b.deg
    d.insert(0, "id", [f"roman_gc_{a.filter}_{i:06d}" for i in range(len(d))])
    g = pd.read_csv("data/gaia/gaia_dr3_gc.csv")
    g = g[g.ra.between(d.ra.min() - .02, d.ra.max() + .02) & g.dec.between(d.dec.min() - .02, d.dec.max() + .02)].copy()
    dt = 2026.8 - 2016.0
    g["ra_e"] = g.ra + g.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(g.dec)) * dt; g["dec_e"] = g.dec + g.pmdec.fillna(0) / 3.6e6 * dt
    G = np.column_stack([(g.ra_e - ra0) * k * 3600, (g.dec_e - dec0) * 3600])
    xy = np.column_stack([(d.ra - ra0) * k * 3600, (d.dec - dec0) * 3600])
    dist, j = cKDTree(G).query(xy, distance_upper_bound=a.radius)  # para cada Roman, o Gaia mais proximo
    ok = np.isfinite(dist)
    d["gaia_source_id"] = pd.array([pd.NA] * len(d), dtype="Int64"); d.loc[ok, "gaia_source_id"] = g.source_id.to_numpy()[j[ok]]
    d["gaia_G"] = np.nan; d.loc[ok, "gaia_G"] = g.phot_g_mean_mag.to_numpy()[j[ok]]
    d["gaia_bp_rp"] = np.nan; d.loc[ok, "gaia_bp_rp"] = g.bp_rp.to_numpy()[j[ok]]
    d["gaia_sep_mas"] = np.nan; d.loc[ok, "gaia_sep_mas"] = dist[ok] * 1e3
    os.makedirs("outputs/catalog", exist_ok=True)
    d.to_parquet(f"outputs/catalog/gc_{a.filter}_v0.parquet", index=False); d.to_csv(f"outputs/catalog/gc_{a.filter}_v0.csv.gz", index=False)
    area = (d.ra.max() - d.ra.min()) * k * (d.dec.max() - d.dec.min())
    print(f"catalogo: {len(d)} fontes | area ~{area*3600:.0f} arcmin2 | l={((d.l+180)%360-180).min():.3f}..{((d.l+180)%360-180).max():.3f} b={d.b.min():.3f}..{d.b.max():.3f}")
    print(f"com contraparte Gaia: {int(ok.sum())} | sem Gaia: {int((~ok).sum())} ({100*(~ok).mean():.2f}%) | densidade {len(d)/area/3600:.0f} fontes/arcmin2")
    print(f"extensas: {int(d.is_extended.sum())} | AB mediana {d.kron_abmag.median():.2f} | AB p99 (fraco) {d.kron_abmag.quantile(.99):.2f}")


if __name__ == "__main__":
    main()
