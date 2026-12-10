"""Estatistica espacial do catalogo de fontes: vizinho mais proximo, correlacao de pares,
arvore geradora minima (MST) e mapa de densidade com anomalias, tudo contra Poisson.

AVISO: o catalogo e do baseline (render, incompleto, e a completude cai perto de estrelas brilhantes
e em campo lotado). Isso cria repulsao artificial em escalas de poucos px. Use --min-peak para
restringir a fontes mais brilhantes (completude mais uniforme). Distancias sao PROJETADAS (2D, px):
nao ha informacao de profundidade.
Uso: python scripts/spatial_stats.py --images GalaxyCenter star-forming_region3 --min-peak 100
"""
import argparse, os, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree, Delaunay
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.ndimage import gaussian_filter
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
OUT = "outputs/baseline"


def poisson(n, w, h, rng):
    return np.column_stack([rng.uniform(0, w, n), rng.uniform(0, h, n)])


def nn_stats(xy, w, h):
    d, _ = cKDTree(xy).query(xy, k=2)
    return d[:, 1]


def clark_evans(xy, w, h, sims, rng):
    obs = nn_stats(xy, w, h).mean()
    ref = np.array([nn_stats(poisson(len(xy), w, h, rng), w, h).mean() for _ in range(sims)])
    return obs, ref.mean(), (obs - ref.mean()) / ref.std(), obs / ref.mean()  # R inclui correcao de borda


def mst_stats(xy):
    tri = Delaunay(xy)
    e = set()
    for s in tri.simplices:
        for a, b in ((0, 1), (1, 2), (0, 2)):
            i, j = sorted((s[a], s[b])); e.add((i, j))
    e = np.array(list(e)); L = np.linalg.norm(xy[e[:, 0]] - xy[e[:, 1]], axis=1)
    g = minimum_spanning_tree(coo_matrix((L, (e[:, 0], e[:, 1])), shape=(len(xy),) * 2))
    m = g.data
    return m.mean(), m.std(), m


def pair_corr(xy, w, h, rng, bins):
    """Landy-Szalay com catalogo aleatorio 5x maior na mesma janela."""
    n = len(xy); rnd = poisson(5 * n, w, h, rng)
    t, tr = cKDTree(xy), cKDTree(rnd)
    cum = lambda a, b: a.count_neighbors(b, bins)
    dd = np.diff(cum(t, t)) / 2.0; rr = np.diff(cum(tr, tr)) / 2.0; dr = np.diff(cum(t, tr)).astype(float)
    nd, nr = n * (n - 1) / 2.0, 5 * n * (5 * n - 1) / 2.0
    return (dd / nd - 2 * dr / (n * 5 * n) + rr / nr) / (rr / nr)


def tile_anomalies(xy, w, h, tile, k_sigma=4.0):
    nx, ny = w // tile, h // tile
    H, _, _ = np.histogram2d(xy[:, 0], xy[:, 1], bins=[nx, ny], range=[[0, nx * tile], [0, ny * tile]])
    H = H.T  # [y, x]
    bg = gaussian_filter(H, 3.0, mode="nearest")  # esperado local suave
    z = (H - bg) / np.sqrt(np.maximum(bg, 1.0))
    disp = H.var() / H.mean()
    rows = [dict(x=(i + .5) * tile, y=(j + .5) * tile, count=int(H[j, i]), expected=round(float(bg[j, i]), 1),
                 z=round(float(z[j, i]), 1)) for j, i in zip(*np.where(np.abs(z) >= k_sigma))]
    return H, z, disp, pd.DataFrame(rows, columns=["x", "y", "count", "expected", "z"]).sort_values("z", key=abs, ascending=False)


def analyse(name, min_peak, sims, tile, seed=3):
    rng = np.random.default_rng(seed)
    df = pd.read_csv(os.path.join(OUT, f"{name}_sources.csv"))
    w, h = Image.open(f"data/galactic_center/{name}.png").size
    df = df[df["peak"] >= min_peak] if "peak" in df and min_peak else df
    xy = df[["x_centroid", "y_centroid"]].to_numpy()
    obs, exp_, z, R = clark_evans(xy, w, h, sims, rng)
    m, s, edges = mst_stats(xy)
    sm = [mst_stats(poisson(len(xy), w, h, rng))[:2] for _ in range(sims)]
    sm = np.array(sm)
    bins = np.geomspace(2, min(w, h) / 4, 25)
    g = pair_corr(xy, w, h, rng, bins)
    H, zmap, disp, an = tile_anomalies(xy, w, h, tile)
    rc = np.sqrt(bins[1:] * bins[:-1])
    pd.DataFrame(dict(r_px=rc, xi=g)).to_csv(os.path.join(OUT, f"{name}_paircorr.csv"), index=False)
    an.to_csv(os.path.join(OUT, f"{name}_tile_anomalies.csv"), index=False)
    # figura
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    ax[0].semilogx(rc, g, "o-"); ax[0].axhline(0, c="k", lw=.5); ax[0].set(xlabel="r (px)", ylabel="xi(r)", title=f"{name}: correlacao de pares")
    ax[1].hist(edges, 60, density=True, alpha=.7); ax[1].set(xlabel="aresta MST (px)", title=f"MST: m={m:.2f} s={s:.2f} (Poisson {sm[:,0].mean():.2f}/{sm[:,1].mean():.2f})")
    im = ax[2].imshow(zmap, cmap="RdBu_r", vmin=-6, vmax=6, extent=[0, w, h, 0]); plt.colorbar(im, ax=ax[2], label="z"); ax[2].set_title(f"anomalias de densidade (tile {tile}px)")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, f"{name}_spatial.png"), dpi=110); plt.close(fig)
    return dict(image=name, n=len(xy), min_peak=min_peak, nn_obs=round(obs, 2), nn_poisson=round(exp_, 2),
                clark_evans_R=round(R, 3), nn_z=round(z, 1), mst_m=round(m, 2), mst_m_poisson=round(sm[:, 0].mean(), 2),
                mst_s=round(s, 2), mst_s_poisson=round(sm[:, 1].mean(), 2), dispersion=round(disp, 2),
                xi_small=round(float(g[:6].mean()), 2), xi_mid=round(float(g[8:14].mean()), 2),
                xi_large=round(float(g[-5:].mean()), 2), n_tile_anomalies=len(an))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--images", nargs="+", default=["GalaxyCenter"])
    ap.add_argument("--min-peak", type=float, default=0)
    ap.add_argument("--sims", type=int, default=20)
    ap.add_argument("--tile", type=int, default=100)
    a = ap.parse_args()
    rows = [analyse(n, a.min_peak, a.sims, a.tile) for n in a.images]
    r = pd.DataFrame(rows); print(r.T.to_string())
    r.to_csv(os.path.join(OUT, f"spatial_summary_minpeak{int(a.min_peak)}.csv"), index=False)
