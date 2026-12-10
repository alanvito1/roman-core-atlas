"""Baseline de deteccao de fontes (photutils DAOStarFinder) nas imagens do Centro Galactico.

ATENCAO: as imagens publicas sao renders (PNG/JPG, 8 bits, com stretch), nao dados fotometricos.
Fluxos/"magnitudes" aqui sao em unidades de brilho do render; servem so para comparar metodos.

Uso:
  python scripts/baseline_detect.py --images star-forming_region2 planetary_nebula1 ...
  python scripts/baseline_detect.py --all [--sigma 5] [--fwhm 3.0]
Saidas em outputs/baseline/: <nome>_sources.csv, <nome>_overlay.png, summary.csv
"""
import argparse, os, time
import numpy as np
import pandas as pd
from PIL import Image
from astropy.stats import sigma_clipped_stats
from photutils.background import Background2D, MedianBackground
from photutils.detection import DAOStarFinder

Image.MAX_IMAGE_PIXELS = None
DATA = "data/galactic_center"
OUT = "outputs/baseline"
NAMES = ["HerbigHaro", "planetary_nebula1", "planetary_nebula2",
         "star-forming_region2", "star-forming_region3", "GalaxyCenter"]


def load_gray(path):
    im = Image.open(path)
    rgba = im.convert("RGBA")
    a = np.asarray(rgba, dtype=np.float32)
    valid = a[..., 3] > 0
    gray = a[..., :3].mean(axis=2)  # luminancia simples dos canais do render
    return gray, valid


def detect(gray, valid, sigma, fwhms):
    """DAOStarFinder em varias escalas (FWHM em px); fontes de escala maior substituem as menores
    que caem dentro do seu raio. Necessario porque estrelas brilhantes/saturadas do render sao largas."""
    from scipy.spatial import cKDTree
    box = max(32, min(gray.shape) // 16)
    bkg = Background2D(gray, (box, box), filter_size=(3, 3),
                       bkg_estimator=MedianBackground(), mask=~valid)
    sub = np.where(valid, gray - bkg.background, 0.0)
    _, _, std = sigma_clipped_stats(sub[valid], sigma=3.0)
    kept = pd.DataFrame()
    for f in sorted(fwhms, reverse=True):  # grandes primeiro
        finder = DAOStarFinder(threshold=sigma * std, fwhm=f, sharpness_range=(0.2, 2.0),
                               roundness_range=(-0.9, 0.9))
        tab = finder(sub, mask=~valid)
        if tab is None or len(tab) == 0:
            continue
        df = tab.to_pandas()
        df["fwhm_scale"] = f
        if len(kept):
            tree = cKDTree(kept[["x_centroid", "y_centroid"]].to_numpy())
            d, j = tree.query(df[["x_centroid", "y_centroid"]].to_numpy())
            df = df[d > np.maximum(0.7 * f, 0.7 * kept["fwhm_scale"].to_numpy()[j])]
        kept = pd.concat([kept, df], ignore_index=True)
    kept["kind"] = "point"
    kept = add_bright_segments(gray, valid, kept)
    return kept, float(std), float(np.median(bkg.background[valid]))


def add_bright_segments(gray, valid, kept, level=190.0, npix=40):
    """Estrelas saturadas/espiculadas: segmentacao em limiar absoluto alto (render de 8 bits, 0-255)
    sobre a imagem suavizada. O desvio-padrao local nao serve aqui: em campo lotado ele e inflado."""
    from scipy.ndimage import gaussian_filter
    from scipy.spatial import cKDTree
    from photutils.segmentation import SourceCatalog, deblend_sources, detect_sources
    sub = gray
    sm = gaussian_filter(gray, 2.0)
    seg = detect_sources(sm, level, n_pixels=npix, mask=~valid)
    if seg is None:
        return kept
    seg = deblend_sources(sm, seg, n_pixels=npix, n_levels=16, contrast=0.1)
    cat = SourceCatalog(sub, seg, convolved_data=sm).to_table().to_pandas()
    big = pd.DataFrame({"x_centroid": cat["x_centroid"], "y_centroid": cat["y_centroid"],
                        "flux": cat["segment_flux"], "peak": cat["max_value"], "n_pixels": cat["area"],
                        "fwhm_scale": 2 * np.sqrt(cat["area"] / np.pi), "kind": "bright_segment"})
    if len(kept):
        tree = cKDTree(big[["x_centroid", "y_centroid"]].to_numpy())
        d, j = tree.query(kept[["x_centroid", "y_centroid"]].to_numpy())
        kept = kept[d > 0.6 * big["fwhm_scale"].to_numpy()[j]]
    return pd.concat([kept, big], ignore_index=True)


def overlay(path_img, df, out_png, max_side=3000):
    from PIL import ImageDraw
    im = Image.open(path_img).convert("RGB")
    s = min(1.0, max_side / max(im.size))
    if s < 1:
        im = im.resize((int(im.width * s), int(im.height * s)), Image.LANCZOS)
    d = ImageDraw.Draw(im)
    r = max(3, int(5 * (s if s < 1 else 1) + 2))
    for x, y, k in zip(df["x_centroid"], df["y_centroid"], df["kind"]):
        rr = r + (6 if k == "bright_segment" else 0)
        d.ellipse([x * s - rr, y * s - rr, x * s + rr, y * s + rr],
                  outline=(255, 0, 255) if k == "bright_segment" else (0, 255, 0))
    im.save(out_png)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--images", nargs="*", default=[])
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--sigma", type=float, default=5.0)
    ap.add_argument("--fwhm", type=float, nargs="+", default=[3.0, 6.0, 12.0, 24.0])
    ap.add_argument("--no-overlay", action="store_true")
    a = ap.parse_args()
    names = NAMES if a.all else a.images
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for n in names:
        p = os.path.join(DATA, n + ".png")
        t0 = time.time()
        gray, valid = load_gray(p)
        df, std, bkg = detect(gray, valid, a.sigma, a.fwhm)
        df.to_csv(os.path.join(OUT, f"{n}_sources.csv"), index=False)
        if not a.no_overlay and len(df):
            overlay(p, df, os.path.join(OUT, f"{n}_overlay.png"))
        h, w = gray.shape
        rows.append(dict(image=n, width=w, height=h, valid_frac=round(float(valid.mean()), 3),
                         bkg_median=round(bkg, 2), noise_std=round(std, 3), n_sources=len(df),
                         per_mpix=round(len(df) / (valid.sum() / 1e6), 0), seconds=round(time.time() - t0, 1)))
        print(rows[-1])
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "summary.csv"), index=False)


if __name__ == "__main__":
    main()
