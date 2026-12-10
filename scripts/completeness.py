"""Completude por injecao-recuperacao: injeta estrelas gaussianas sinteticas na luminancia do render,
roda o detector do baseline e mede a fracao recuperada por amplitude.

Controle: fracao de posicoes aleatorias SEM injecao que casam com o catalogo original (acerto por acaso).
Uso: python scripts/completeness.py --images planetary_nebula1 HerbigHaro --n 250
"""
import argparse, os, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(__file__))
import baseline_detect as bd

AMPS = (10, 20, 35, 55, 80, 120, 170)  # pico adicionado (unidades do render 0-255)


def inject(gray, xy, amp, fwhm=3.0):
    sig = fwhm / 2.355
    out = gray.copy()
    r = int(4 * sig) + 1
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    for x, y in xy:
        xi, yi = int(round(x)), int(round(y))
        dx, dy = x - xi, y - yi
        psf = amp * np.exp(-0.5 * ((xx - dx) ** 2 + (yy - dy) ** 2) / sig ** 2)
        y0, y1, x0, x1 = yi - r, yi + r + 1, xi - r, xi + r + 1
        out[y0:y1, x0:x1] = np.minimum(255.0, out[y0:y1, x0:x1] + psf)
    return out


def match_frac(det_xy, xy, tol):
    d, _ = cKDTree(det_xy).query(xy)
    return float(np.mean(d <= tol))


def run(name, n, seed, tol=2.0, fwhm=3.0):
    gray, valid = bd.load_gray(os.path.join(bd.DATA, name + ".png"))
    h, w = gray.shape
    rng = np.random.default_rng(seed)
    base, _, _ = bd.detect(gray, valid, 5.0, [3.0, 6.0, 12.0, 24.0])
    bxy = base[["x_centroid", "y_centroid"]].to_numpy()
    rows = []
    for amp in AMPS:
        # posicoes afastadas >= 25 px entre si e das bordas, para nao se misturarem entre si
        pts = []
        while len(pts) < n:
            p = (rng.uniform(15, w - 15), rng.uniform(15, h - 15))
            if all((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 > 625 for q in pts):
                pts.append(p)
        pts = np.array(pts)
        det, _, _ = bd.detect(inject(gray, pts, amp, fwhm), valid, 5.0, [3.0, 6.0, 12.0, 24.0])
        dxy = det[["x_centroid", "y_centroid"]].to_numpy()
        rec = match_frac(dxy, pts, tol)
        chance = match_frac(bxy, pts, tol)  # sem injecao: casa com estrela ja existente
        # correcao: P(rec) = c + (1-c)*C  ->  C = (rec - c)/(1 - c)
        corr = max(0.0, (rec - chance) / (1 - chance))
        rows.append(dict(image=name, amp=amp, injected=n, recovered_raw=round(rec, 3),
                         chance=round(chance, 3), completeness=round(corr, 3)))
        print(rows[-1], flush=True)
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--images", nargs="+", default=["planetary_nebula1"])
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    os.makedirs(bd.OUT, exist_ok=True)
    allrows = sum((run(n, a.n, a.seed) for n in a.images), [])
    pd.DataFrame(allrows).to_csv(os.path.join(bd.OUT, "completeness.csv"), index=False)
