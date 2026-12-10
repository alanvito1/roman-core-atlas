"""Multi-filter catalog v1: starts from the F158 catalog (v0) and attaches, per filter, the nearest source (<= --radius arcsec)
from the MAST L4 catalog. For each skycell/filter it uses the visit with the most sources (discards partial visits).
New columns: ab_<f>, aberr_<f>, sep_<f>_mas; AB colors between neighboring filters. Output: outputs/catalog/gc_multiband_v1.parquet
--pos psf: starts from gc_f158_v2 (PSF positions) and matches against ra_psf/dec_psf of the other filters; output gc_multiband_v2.parquet.
Usage: python scripts/build_catalog_multiband.py [--radius 0.1] [--pos psf]
"""
import argparse, glob, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

FILTERS = ["f062", "f087", "f106", "f129", "f184", "f213"]


def best_files(filt):
    by_sky = {}
    for f in glob.glob(f"data/mast/mastDownload/roman/*_{filt}/*_cat.parquet"):
        parts = os.path.basename(f).split("_")
        n = len(pd.read_parquet(f, columns=["ra"]))
        if n > by_sky.get(parts[3], (0, None))[0]:
            by_sky[parts[3]] = (n, f, parts[2])
    return by_sky


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--radius", type=float, default=0.1); ap.add_argument("--pos", choices=["centroid", "psf"], default="centroid")
    a = ap.parse_args(); psf = a.pos == "psf"; ver = "v2" if psf else "v1"
    base = pd.read_parquet(f"outputs/catalog/gc_f158_{'v2' if psf else 'v0'}.parquet")
    ra0, dec0 = base.ra.median(), base.dec.median(); k = np.cos(np.radians(dec0))
    xy = lambda ra, dec: np.column_stack([(np.asarray(ra) - ra0) * k * 3600, (np.asarray(dec) - dec0) * 3600])
    B = xy(base.ra, base.dec)
    base = base.rename(columns={"kron_abmag": "ab_f158", "kron_abmag_err": "aberr_f158"})
    for filt in FILTERS:
        sel = best_files(filt)
        cats = [pd.read_parquet(f, columns=["ra", "dec", "ra_psf", "dec_psf", "kron_abmag", "kron_abmag_err"]) for (_, f, _) in sel.values()]
        c = pd.concat(cats, ignore_index=True)
        if psf: c["ra"], c["dec"] = c.ra_psf.fillna(c.ra), c.dec_psf.fillna(c.dec)
        d, j = cKDTree(xy(c.ra, c.dec)).query(B, distance_upper_bound=a.radius); ok = np.isfinite(d)
        base[f"ab_{filt}"] = np.nan; base[f"aberr_{filt}"] = np.nan; base[f"sep_{filt}_mas"] = np.nan
        base.loc[ok, f"ab_{filt}"] = c.kron_abmag.to_numpy()[j[ok]]; base.loc[ok, f"aberr_{filt}"] = c.kron_abmag_err.to_numpy()[j[ok]]
        base.loc[ok, f"sep_{filt}_mas"] = d[ok] * 1e3
        print(f"{filt}: {len(sel)} skycells, {len(c)} sources in the filter | detected in F158: {ok.sum()} ({100*ok.mean():.1f}%) | median sep {np.median(d[ok])*1e3:.0f} mas")
    # AB colors (extinction: F062-F158 and F106-F213 are the most sensitive)
    for x, y in (("f062", "f158"), ("f087", "f158"), ("f106", "f158"), ("f129", "f184"), ("f158", "f213"), ("f106", "f213")):
        base[f"col_{x}_{y}"] = base[f"ab_{x}"] - base[f"ab_{y}"]
    os.makedirs("outputs/catalog", exist_ok=True)
    base.to_parquet(f"outputs/catalog/gc_multiband_{ver}.parquet", index=False)
    print(f"{ver}: {len(base)} sources, {base.shape[1]} columns")
    n = base[[f"ab_{f}" for f in ["f106", "f129", "f158", "f184", "f213"]]].notna().sum(1)
    print("sources with >=4 of the 5 NIR filters (F106,F129,F158,F184,F213):", int((n >= 4).sum()))
    for c in ("col_f106_f158", "col_f158_f213", "col_f106_f213"):
        s = base[c].dropna(); print(f"{c}: n={len(s)} median={s.median():.2f} p5={s.quantile(.05):.2f} p95={s.quantile(.95):.2f}")


if __name__ == "__main__":
    main()
