"""Exports the release catalog (Parquet + CSV.gz) and the screening lists from outputs/catalog/gc_multiband_v1.parquet.

Adds: quality (0=good) from simple, documented criteria; n_nir (NIR filters detected); lists:
 - gc_ir_bright_no_gaia: AB_F158 < --bright and no Gaia counterpart (very red giants, invisible to Gaia)
 - gaia_no_roman: Gaia stars (G<17) inside the area with no Roman counterpart (likely saturation/blend)
 - gc_color_outliers: F158-F213 color more than 4 robust sigma from the local median (30" surroundings)
Outputs: outputs/catalog/release/*. Usage: python scripts/export_catalog.py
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
    q |= (d.is_extended.to_numpy().astype(int)) * 1          # bit0: flagged extended (usually a blend)
    q |= (d.det_significance.to_numpy() < 7) * 2             # bit1: weak detection (<7 sigma)
    q |= (d.warning_flags.to_numpy() != 0) * 4               # bit2: MAST warning_flags
    q |= (d.nn_distance.to_numpy() < 0.2) * 8                # bit3: neighbor within <0.2" (probable blend)
    q |= ((d.sharpness.isna()) | (d.sharpness < 0.2) | (d.sharpness > 0.9)).to_numpy().astype(int) * 16  # bit4: sharpness outside 0.2-0.9 (p5-p95 = 0.28-0.63)
    d["quality"] = q
    out = d.drop(columns=["dust_ebv"])  # the catalog's dust_ebv is not useful (74-102), see docs/VALIDATION.md
    out.to_parquet("outputs/catalog/release/gc_roman_v1.parquet", index=False); out.to_csv("outputs/catalog/release/gc_roman_v1.csv.gz", index=False)
    print(f"release: {len(out)} sources, {out.shape[1]} columns | quality==0: {(q==0).sum()}, excluding the extended bit: {((q & ~1)==0).sum()} ({100*(q==0).mean():.1f}%)")
    print("bits:", {b: int(((q >> i) & 1).sum()) for i, b in enumerate(["extended", "weak<7sig", "warning", "neighbor<0.2\"", "sharpness out of range"])})
    br = d[(d.ab_f158 < a.bright) & d.gaia_source_id.isna()].sort_values("ab_f158")
    br.drop(columns=["dust_ebv"]).to_csv("outputs/catalog/release/gc_ir_bright_no_gaia.csv", index=False)
    print(f"IR-bright (F158<{a.bright}) without Gaia: {len(br)} of {(d.ab_f158 < a.bright).sum()}")
    # Gaia without Roman
    g = pd.read_csv("data/gaia/gaia_dr3_gc.csv"); ra0, dec0 = d.ra.median(), d.dec.median(); k = np.cos(np.radians(dec0))
    g = g[g.ra.between(d.ra.min(), d.ra.max()) & g.dec.between(d.dec.min(), d.dec.max())].copy()
    dt = 10.8; g["ra_e"] = g.ra + g.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(g.dec)) * dt; g["dec_e"] = g.dec + g.pmdec.fillna(0) / 3.6e6 * dt
    xy = lambda r, de: np.column_stack([(r - ra0) * k * 3600, (de - dec0) * 3600])
    tree = cKDTree(xy(d.ra.to_numpy(), d.dec.to_numpy())); dist, j = tree.query(xy(g.ra_e.to_numpy(), g.dec_e.to_numpy()))
    # inside the covered area: Roman neighbor within <3" (discards corners outside the diamond-shaped patch)
    g["nearest_roman_arcsec"] = dist; g = g[dist < 3.0]; g["roman_match_0p15"] = g.nearest_roman_arcsec < 0.15
    nm = g[~g.roman_match_0p15]; nm.to_csv("outputs/catalog/release/gaia_no_roman.csv", index=False)
    print(f"Gaia G<17 in area: {len(g)} | without Roman within <0.15\": {len(nm)}  (median G {nm.phot_g_mean_mag.median():.1f})")
    # local color outliers
    c = d.dropna(subset=["col_f158_f213"]).reset_index(drop=True); cx = np.column_stack([(c.ra - ra0) * k * 3600, (c.dec - dec0) * 3600])
    t2 = cKDTree(cx); nb = t2.query_ball_point(cx, 30.0)
    med = np.array([np.median(c.col_f158_f213.to_numpy()[i]) for i in nb]); mad = np.array([1.4826 * np.median(abs(c.col_f158_f213.to_numpy()[i] - m)) for i, m in zip(nb, med)])
    c["col_z_local"] = (c.col_f158_f213 - med) / np.maximum(mad, 0.05)
    o = c[(abs(c.col_z_local) > 4) & ((c.quality & ~1) == 0) & (c.ab_f158 < 19.5)].sort_values("col_z_local")
    o.drop(columns=["dust_ebv"]).to_csv("outputs/catalog/release/gc_color_outliers.csv", index=False)
    print(f"local color outliers (|z|>4, quality 0 ignoring extended, F158<19.5): {len(o)} | blue {(o.col_z_local<0).sum()} | red {(o.col_z_local>0).sum()}")
    print(o[["id", "ra", "dec", "ab_f158", "col_f158_f213", "col_z_local", "gaia_source_id"]].head(6).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
