"""Compares the Roman reddening map (F158-F213 colour per 12" cell) with the Herschel Hi-GAL PPMAP dust column density (Marsh et al.).

Hi-GAL data (public, Cardiff ViaLactea/PPMAP): data/higal/l000_cdens.fits (N(H2), 1e20 cm^-2, 6" pixels, ~12" resolution) and
l000_temp.fits. Download: https://www.astro.cf.ac.uk/research/ViaLactea/PPMAP_Results/l000_results/
Steps: same (l,b) cells as scripts/reddening_map.py; mean Hi-GAL value per cell; Spearman correlation of the raw maps and of the
high-pass (small-scale) maps; null from translating the Hi-GAL map by 1-4 arcmin; plus a figure docs/img/higal_vs_roman.png.
Usage: python scripts/higal_compare.py [--cell 12]
"""
import argparse
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser(); ap.add_argument("--cell", type=float, default=12.0); ap.add_argument("--maxmag", type=float, default=19.5)
ap.add_argument("--min-stars", type=int, default=12)
a = ap.parse_args()

d = pd.read_parquet("outputs/catalog/gc_multiband_v1.parquet")
l = ((d.l + 180) % 360) - 180; b = d.b
l0, b0 = l.median(), b.median()
x = (l - l0) * 3600; y = (b - b0) * 3600
d["ix"] = np.floor(x / a.cell).astype(int); d["iy"] = np.floor(y / a.cell).astype(int)
good = (~d.is_extended) & (d.ab_f158 < a.maxmag) & (d.aberr_f158 < 0.1) & (d.aberr_f213 < 0.1) & d.col_f158_f213.notna()
g = d[good]
grp = g.groupby(["iy", "ix"]).col_f158_f213.agg(["median", "size"]).reset_index()
grp = grp[grp["size"] >= a.min_stars]
ix0, iy0 = d.ix.min(), d.iy.min()
nx, ny = d.ix.max() - ix0 + 1, d.iy.max() - iy0 + 1
C = np.full((ny, nx), np.nan); C[grp.iy - iy0, grp.ix - ix0] = grp["median"]

# Hi-GAL value averaged over each cell (Hi-GAL pixel = 6", so a 12" cell = 2x2 pixels)
def load(name):
    h = fits.open(f"data/higal/{name}"); return h[0].data.astype(float), WCS(h[0].header)
N, w = load("l000_cdens.fits"); T, _ = load("l000_temp.fits")
def to_cells(img, dl=0.0, db=0.0):
    """img sampled at the cell centres (+ offset in arcsec dl, db), averaging a (cell/6")^2 block around each centre"""
    cx = (np.arange(nx) + ix0 + 0.5) * a.cell + dl; cy = (np.arange(ny) + iy0 + 0.5) * a.cell + db
    LL, BB = np.meshgrid(l0 + cx / 3600, b0 + cy / 3600)
    px, py = w.world_to_pixel_values(LL % 360, BB)
    img = np.where(np.isfinite(img), img, np.nanmedian(img))   # uniform_filter propagates NaN along whole lines
    sm = ndi.uniform_filter(img, size=max(int(round(a.cell / 6)), 1), mode="nearest")
    return ndi.map_coordinates(sm, [py, px], order=1, mode="nearest")
H = to_cells(N); Ht = to_cells(T)

def hp(m, s=4):
    f = np.where(np.isfinite(m), m, np.nanmedian(m)); return f - ndi.gaussian_filter(f, s)
def rho(A, B, mask=None):
    ok = np.isfinite(A) & np.isfinite(B)
    return spearmanr(A[ok], B[ok])[0], int(ok.sum())
r_raw, n = rho(C, H); r_T, _ = rho(C, Ht)
r_hp, _ = rho(hp(C), hp(H))
print(f"cells with Roman colour: {n}; Hi-GAL N(H2) in these cells: median {np.nanmedian(H[np.isfinite(C)]):.0f}e20 cm-2 (p5-p95 {np.nanpercentile(H[np.isfinite(C)],5):.0f}-{np.nanpercentile(H[np.isfinite(C)],95):.0f}); T median {np.nanmedian(Ht[np.isfinite(C)]):.1f} K")
print(f"Spearman(F158-F213, N(H2)) = {r_raw:.2f} | with dust temperature = {r_T:.2f} | high-pass (sigma=4 cells) = {r_hp:.2f}")
# null: translate Hi-GAL by 60-240" in 8 directions
nul_raw, nul_hp = [], []
for dist in (60, 120, 180, 240):
    for ang in np.arange(0, 360, 45):
        dl, db = dist * np.cos(np.radians(ang)), dist * np.sin(np.radians(ang))
        Hs = to_cells(N, dl, db)
        nul_raw.append(rho(C, Hs)[0]); nul_hp.append(rho(hp(C), hp(Hs))[0])
print(f"null (Hi-GAL shifted 1-4'): raw {np.mean(nul_raw):.2f}+-{np.std(nul_raw):.2f} (min {np.min(nul_raw):.2f}, max {np.max(nul_raw):.2f}); "
      f"high-pass {np.mean(nul_hp):.2f}+-{np.std(nul_hp):.2f} (min {np.min(nul_hp):.2f}, max {np.max(nul_hp):.2f})")
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
for k, (img, t, cm) in enumerate([(C, "Roman F158-F213 (median per cell)", "magma"), (np.log10(H), "Hi-GAL log10 N(H2) [1e20 cm-2]", "viridis")]):
    im = ax[k].imshow(img, origin="lower", cmap=cm); ax[k].set_title(t); plt.colorbar(im, ax=ax[k], shrink=.8)
ok = np.isfinite(C) & np.isfinite(H)
ax[2].hexbin(np.log10(H[ok]), C[ok], gridsize=40, bins="log", cmap="Greys"); ax[2].set_xlabel("log10 N(H2) Hi-GAL"); ax[2].set_ylabel("F158-F213")
ax[2].set_title(f"Spearman {r_raw:.2f} (high-pass {r_hp:.2f}; shifted-map null {np.mean(nul_raw):.2f}±{np.std(nul_raw):.2f})")
plt.tight_layout(); plt.savefig("docs/img/higal_vs_roman.png", dpi=110)
pd.DataFrame({"r_raw": [r_raw], "r_temp": [r_T], "r_highpass": [r_hp], "null_raw_mean": [np.mean(nul_raw)], "null_raw_sd": [np.std(nul_raw)],
              "null_hp_mean": [np.mean(nul_hp)], "null_hp_sd": [np.std(nul_hp)], "n_cells": [n]}).to_csv("outputs/reddening/higal_vs_roman.csv", index=False)
