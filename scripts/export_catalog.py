"""Exporta o catalogo de release (Parquet + CSV.gz) e as listas de triagem a partir de outputs/catalog/gc_multiband_v1.parquet.

Adiciona: quality (0=boa) por criterios simples e documentados; n_nir (filtros NIR detectados); listas:
 - gc_ir_bright_no_gaia: AB_F158 < --bright e sem contraparte Gaia (gigantes muito avermelhadas, invisiveis ao Gaia)
 - gaia_no_roman: estrelas Gaia (G<17) dentro da area sem contraparte Roman (provavel saturacao/blend)
 - gc_color_outliers: cor F158-F213 a mais de 4 sigma robustos da mediana local (arredores 30")
Saidas: outputs/catalog/release/*. Uso: python scripts/export_catalog.py
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--bright", type=float, default=16.0)
    a = ap.parse_args(); os.makedirs("outputs/catalog/release", exist_ok=True)
    d = pd.read_parquet("outputs/catalog/gc_multiband_v1.parquet")
    nir = ["ab_f106", "ab_f129", "ab_f158", "ab_f184", "ab_f213"]; d["n_nir"] = d[nir].notna().sum(axis=1)
    q = np.zeros(len(d), int)
    q |= (d.is_extended.to_numpy().astype(int)) * 1          # bit0: marcada extensa (em geral blend)
    q |= (d.det_significance.to_numpy() < 7) * 2             # bit1: deteccao fraca (<7 sigma)
    q |= (d.warning_flags.to_numpy() != 0) * 4               # bit2: warning_flags do MAST
    q |= (d.nn_distance.to_numpy() < 0.2) * 8                # bit3: vizinha a <0,2" (blend provavel)
    q |= ((d.sharpness.isna()) | (d.sharpness < 0.2) | (d.sharpness > 0.9)).to_numpy().astype(int) * 16  # bit4: sharpness fora de 0,2-0,9 (p5-p95 = 0,28-0,63)
    d["quality"] = q
    out = d.drop(columns=["dust_ebv"])  # dust_ebv do catalogo nao e util (74-102), ver docs/VALIDACAO.md
    out.to_parquet("outputs/catalog/release/gc_roman_v1.parquet", index=False); out.to_csv("outputs/catalog/release/gc_roman_v1.csv.gz", index=False)
    print(f"release: {len(out)} fontes, {out.shape[1]} colunas | quality==0: {(q==0).sum()}, sem a bit extensa: {((q & ~1)==0).sum()} ({100*(q==0).mean():.1f}%)")
    print("bits:", {b: int(((q >> i) & 1).sum()) for i, b in enumerate(["extensa", "fraca<7sig", "warning", "vizinha<0.2\"", "sharpness fora"])})
    br = d[(d.ab_f158 < a.bright) & d.gaia_source_id.isna()].sort_values("ab_f158")
    br.drop(columns=["dust_ebv"]).to_csv("outputs/catalog/release/gc_ir_bright_no_gaia.csv", index=False)
    print(f"IR brilhantes (F158<{a.bright}) sem Gaia: {len(br)} de {(d.ab_f158 < a.bright).sum()}")
    # Gaia sem Roman
    g = pd.read_csv("data/gaia/gaia_dr3_gc.csv"); ra0, dec0 = d.ra.median(), d.dec.median(); k = np.cos(np.radians(dec0))
    g = g[g.ra.between(d.ra.min(), d.ra.max()) & g.dec.between(d.dec.min(), d.dec.max())].copy()
    dt = 10.8; g["ra_e"] = g.ra + g.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(g.dec)) * dt; g["dec_e"] = g.dec + g.pmdec.fillna(0) / 3.6e6 * dt
    xy = lambda r, de: np.column_stack([(r - ra0) * k * 3600, (de - dec0) * 3600])
    tree = cKDTree(xy(d.ra.to_numpy(), d.dec.to_numpy())); dist, j = tree.query(xy(g.ra_e.to_numpy(), g.dec_e.to_numpy()))
    # dentro da area coberta: vizinho Roman a <3" (descarta cantos fora do retalho em forma de losango)
    g["nearest_roman_arcsec"] = dist; g = g[dist < 3.0]; g["roman_match_0p15"] = g.nearest_roman_arcsec < 0.15
    nm = g[~g.roman_match_0p15]; nm.to_csv("outputs/catalog/release/gaia_no_roman.csv", index=False)
    print(f"Gaia G<17 na area: {len(g)} | sem Roman a <0,15\": {len(nm)}  (G mediana {nm.phot_g_mean_mag.median():.1f})")
    # outliers de cor locais
    c = d.dropna(subset=["col_f158_f213"]).reset_index(drop=True); cx = np.column_stack([(c.ra - ra0) * k * 3600, (c.dec - dec0) * 3600])
    t2 = cKDTree(cx); nb = t2.query_ball_point(cx, 30.0)
    med = np.array([np.median(c.col_f158_f213.to_numpy()[i]) for i in nb]); mad = np.array([1.4826 * np.median(abs(c.col_f158_f213.to_numpy()[i] - m)) for i, m in zip(nb, med)])
    c["col_z_local"] = (c.col_f158_f213 - med) / np.maximum(mad, 0.05)
    o = c[(abs(c.col_z_local) > 4) & ((c.quality & ~1) == 0) & (c.ab_f158 < 19.5)].sort_values("col_z_local")
    o.drop(columns=["dust_ebv"]).to_csv("outputs/catalog/release/gc_color_outliers.csv", index=False)
    print(f"outliers de cor local (|z|>4, quality 0 ignorando extensa, F158<19,5): {len(o)} | azuis {(o.col_z_local<0).sum()} | vermelhos {(o.col_z_local>0).sum()}")
    print(o[["id", "ra", "dec", "ab_f158", "col_f158_f213", "col_z_local", "gaia_source_id"]].head(6).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
