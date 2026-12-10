"""'Teia' de poeira do Centro Galactico: extrai filamentos escuros (extincao) do mosaico completo,
esqueletiza e mede comprimentos, juncoes (hubs), orientacao e grandes aglomerados.

Observacao: no centro galactico a 'teia cosmica' em escala de galaxias nao se aplica (sao estrelas do bulbo);
a estrutura em forma de teia que existe aqui e a poeira interestelar (nuvens escuras/filamentos).
Escala aproximada: ~3 arcsec/px (campo 3,42 x 3,35 graus em 3617x4000 px) => ~0,12 pc/px a 8 kpc.
Uso: python scripts/dust_web.py
"""
import os
import numpy as np, pandas as pd
from PIL import Image
from scipy import ndimage as ndi
from skimage.filters import frangi, apply_hysteresis_threshold
from skimage.morphology import skeletonize, remove_small_objects
Image.MAX_IMAGE_PIXELS = None
SRC = "data/galactic_center/galactic-center_mosaic_STScI-01M91239P2E7R443PXVB8R7Y3H.jpg"
OUT = "outputs/baseline"
os.makedirs(OUT, exist_ok=True)

rgb = np.asarray(Image.open(SRC).convert("RGB"), dtype=np.float32)
lum = rgb.mean(2)
valid = ndi.binary_opening(lum > 6, iterations=2)
valid0 = ndi.binary_erosion(ndi.binary_fill_holes(valid), iterations=4)  # mascara real do mosaico
valid = ndi.binary_erosion(valid0, iterations=90)  # margem: o suavizado de 60 px propaga o degrau da borda das bordas do mosaico
# remove estrelas: piso local (percentil baixo) e suaviza
floor = ndi.percentile_filter(lum, 25, size=9)
L = np.log(ndi.gaussian_filter(floor, 1.5) + 5.0)
L[~valid0] = np.median(L[valid0])
D = -(L - ndi.gaussian_filter(L, 60))  # poeira = positivo (escuro), sem gradiente de fundo
F = frangi(D, sigmas=[2, 3, 5, 8], black_ridges=False)  # cristas claras em D = filamentos escuros
F[~valid] = 0
lo, hi = np.percentile(F[valid], 93), np.percentile(F[valid], 99)  # histerese: so crista forte e suas extensoes
mask = remove_small_objects(apply_hysteresis_threshold(F, lo, hi), 80)
skel = skeletonize(mask) & valid
# vizinhos no esqueleto -> juncoes
nb = ndi.convolve(skel.astype(np.uint8), np.ones((3, 3), np.uint8), mode="constant") - 1
junc = skel & (nb >= 3)
jl, jn = ndi.label(ndi.binary_dilation(junc, iterations=2))
hubs = ndi.center_of_mass(junc, jl, range(1, jn + 1))
# componentes conectados do esqueleto
cl, cn = ndi.label(skel, structure=np.ones((3, 3)))
sizes = np.bincount(cl.ravel())[1:]
MINC = 50  # componentes menores que isso sao tratados como ruido nas estatisticas
sig_sizes = sizes[sizes >= MINC]
# orientacao local (autovetor do Hessiano a sigma=3) nos pixels do esqueleto
from skimage.feature import hessian_matrix, hessian_matrix_eigvals
Hrr, Hrc, Hcc = hessian_matrix(D, sigma=3, order="rc")
theta = 0.5 * np.arctan2(2 * Hrc, Hcc - Hrr)  # direcao da maior curvatura (perpendicular a crista)
ridge_dir = np.degrees(theta[skel] + np.pi / 2) % 180  # 0 = horizontal (eixo x da imagem)
hist, edges = np.histogram(ridge_dir, bins=18, range=(0, 180))
# eixo do plano galactico: eixo principal da luminosidade suavizada
# plano = banda mais avermelhada (razao R/B suavizada); luminancia nao serve (ceu azul acima e mais claro)
red = ndi.gaussian_filter(np.where(valid, rgb[..., 0] / (rgb[..., 2] + 5.0), 0), 120); yy, xx = np.mgrid[:red.shape[0], :red.shape[1]]
w = np.clip(red - np.percentile(red[valid], 60), 0, None) * valid
cx, cy = (w * xx).sum() / w.sum(), (w * yy).sum() / w.sum()
cov = np.cov(np.vstack([(xx - cx).ravel(), (yy - cy).ravel()]), aweights=w.ravel())
ev, evec = np.linalg.eigh(cov); plane_ang = np.degrees(np.arctan2(-evec[1, 1], evec[0, 1])) % 180
rel = (ridge_dir - plane_ang) % 180
rel_hist, _ = np.histogram(rel, bins=9, range=(0, 180))
# anomalias: tiles com muita/pouca poeira filamentar
T = 128; ny, nx = skel.shape[0] // T, skel.shape[1] // T
dens = skel[:ny * T, :nx * T].reshape(ny, T, nx, T).sum((1, 3)).astype(float)
vfrac = valid[:ny * T, :nx * T].reshape(ny, T, nx, T).mean((1, 3))
ok = vfrac > 0.9
mu, sd = dens[ok].mean(), dens[ok].std()
rows = [dict(x=int((i + .5) * T), y=int((j + .5) * T), skel_px=int(dens[j, i]), z=round(float((dens[j, i] - mu) / sd), 1))
        for j in range(ny) for i in range(nx) if ok[j, i] and abs((dens[j, i] - mu) / sd) >= 3]
pd.DataFrame(rows).sort_values("z", key=abs, ascending=False).to_csv(f"{OUT}/dust_tile_anomalies.csv", index=False)
big_c = np.argsort(sizes)[::-1][:15]
rows = []
for k in big_c:
    ys, xs = np.where(cl == k + 1)
    rows.append(dict(rank=len(rows) + 1, length_px=int(sizes[k]), cx=int(xs.mean()), cy=int(ys.mean()),
                     bbox_w=int(np.ptp(xs)), bbox_h=int(np.ptp(ys))))
pd.DataFrame(rows).to_csv(f"{OUT}/dust_longest_filaments.csv", index=False)
hub_df = pd.DataFrame([dict(x=int(c), y=int(r)) for r, c in hubs])
# hubs densos: contagem por tile
hc = np.zeros_like(dens)
for r, c in hubs:
    j, i = int(r) // T, int(c) // T
    if j < ny and i < nx: hc[j, i] += 1
summary = dict(valid_frac=round(float(valid.mean()), 3), skeleton_px=int(skel.sum()), components=int(cn), components_ge50=int(len(sig_sizes)),
               longest_px=int(sizes.max()), median_component_px=float(np.median(sig_sizes)), junctions=int(jn),
               junction_per_1000px=round(1000 * jn / skel.sum(), 1), plane_axis_deg=round(float(plane_ang), 1),
               dominant_ridge_deg=float(edges[np.argmax(hist)]), rel_to_plane_hist=rel_hist.tolist(),
               tile_anomalies=len(rows))
print(summary); pd.DataFrame([summary]).to_csv(f"{OUT}/dust_summary.csv", index=False)
# figura
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(20, 8), gridspec_kw=dict(width_ratios=[1.6, .7, .7]))
ax[0].imshow(rgb.astype(np.uint8)); ys, xs = np.where(skel); ax[0].scatter(xs, ys, s=.15, c="cyan", alpha=.7)
if len(hub_df): ax[0].scatter(hub_df.x, hub_df.y, s=3, c="yellow", alpha=.8)
ax[0].set_title("filamentos de poeira (ciano) e juncoes (amarelo)"); ax[0].axis("off")
ax[1].bar(np.arange(9) * 20 + 10, rel_hist, width=18); ax[1].set(xlabel="angulo da crista relativo ao eixo do plano (graus)", title="orientacao")
ax[2].loglog(np.sort(sig_sizes)[::-1], np.arange(1, len(sig_sizes) + 1), "o", ms=3); ax[2].set(xlabel="comprimento (px)", ylabel="rank", title="componentes (Zipf)")
fig.tight_layout(); fig.savefig(f"{OUT}/dust_web.png", dpi=90)
# expoente da cauda (MLE de Hill nos 10% maiores)
tail = np.sort(sig_sizes)[int(.5 * len(sig_sizes)):]; xm = tail.min()
print("alpha_tail (Hill) =", round(1 + len(tail) / np.sum(np.log(tail / xm)), 2), "xmin", xm, "n_tail", len(tail))
