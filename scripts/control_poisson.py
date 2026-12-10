"""Controle: campo sintetico com estrelas em posicoes Poisson (sem estrutura real), mesma janela,
mesmo ruido e mesma funcao de luminosidade aproximada, passado pelo MESMO detector.
O que sobra de 'estrutura' aqui (ex.: repulsao em poucos px) e artefato do detector, nao do ceu.
Uso: python scripts/control_poisson.py --like star-forming_region2
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import baseline_detect as bd, completeness as cp, spatial_stats as ss

ap = argparse.ArgumentParser(); ap.add_argument("--like", default="star-forming_region2"); a = ap.parse_args()
rng = np.random.default_rng(11)
cat = pd.read_csv(f"{bd.OUT}/{a.like}_sources.csv")
gray, valid = bd.load_gray(f"{bd.DATA}/{a.like}.png"); h, w = gray.shape
n = len(cat)
# campo de fundo suave + ruido com o desvio medido; amplitudes ~ lei de potencia (muitas fracas)
bkg = float(np.median(gray)); noise = float(np.std(gray - bd.gaussian_filter(gray, 8))) if hasattr(bd, "gaussian_filter") else 15.0
from scipy.ndimage import gaussian_filter
noise = float(np.std(gray - gaussian_filter(gray, 8)))
img = np.full((h, w), bkg, np.float32) + rng.normal(0, noise * 0.6, (h, w)).astype(np.float32)
amps = 25 * (1 - rng.uniform(0, 1, int(n * 1.4))) ** (-1 / 1.2)  # Pareto, minimo 25
amps = np.minimum(amps, 200)
pts = np.column_stack([rng.uniform(15, w - 15, len(amps)), rng.uniform(15, h - 15, len(amps))])
for (x, y), amp in zip(pts, amps):
    img = cp.inject(img, [(x, y)], amp) if False else img
# injecao em lote (mais rapida): soma gaussianas por estrela
sig = 3.0 / 2.355; r = 6
yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
for (x, y), amp in zip(pts, amps):
    xi, yi = int(round(x)), int(round(y))
    psf = amp * np.exp(-0.5 * ((xx - (x - xi)) ** 2 + (yy - (y - yi)) ** 2) / sig ** 2)
    img[yi - r:yi + r + 1, xi - r:xi + r + 1] += psf
img = np.clip(img, 0, 255)
det, _, _ = bd.detect(img, np.ones_like(img, bool), 5.0, [3.0, 6.0, 12.0, 24.0])
xy = det[["x_centroid", "y_centroid"]].to_numpy()
true_R = ss.clark_evans(pts, w, h, 20, rng)[3]
obs, exp_, z, R = ss.clark_evans(xy, w, h, 20, rng)
m, s, _ = ss.mst_stats(xy); sm = np.array([ss.mst_stats(ss.poisson(len(xy), w, h, rng))[:2] for _ in range(20)])
bins = np.geomspace(2, min(w, h) / 4, 25); g = ss.pair_corr(xy, w, h, rng, bins)
res = dict(like=a.like, injected=len(pts), detected=len(xy), R_true_positions=round(true_R, 3),
           R_after_detector=round(R, 3), mst_s=round(s, 2), mst_s_poisson=round(sm[:, 1].mean(), 2),
           xi_small=round(float(g[:6].mean()), 2), xi_mid=round(float(g[8:14].mean()), 2), xi_large=round(float(g[-5:].mean()), 2))
print(res); pd.DataFrame([res]).to_csv(f"{bd.OUT}/control_{a.like}.csv", index=False)
