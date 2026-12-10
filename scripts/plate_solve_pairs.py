"""STATUS: NAO CONVERGIU (ver docs/VALIDACAO.md, tentativas 4-6). Nao use sem checar o teste nulo.

Plate solve por votacao de pares (sem supor orientacao) usando estrelas AZUIS/brancas de primeiro plano.

Por que: no render, o brilho das estrelas laranja do bojo nao tem relacao com a magnitude G do Gaia (muito
avermelhadas). Estrelas azuis/brancas (pouco avermelhadas) sao brilhantes nos dois. Pares de estrelas de cada lado
votam em (paridade, rotacao, escala); depois o deslocamento e votado e refinado. Teste nulo no final.
Uso: python scripts/plate_solve_pairs.py [--nmax 1500] [--dmin 300 --dmax 1000]
Saidas: outputs/plate_hires/blue_detections.csv, pairs_report.json
"""
import argparse, json, os, sys, time
import numpy as np, pandas as pd
from PIL import Image
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
import astropy.units as u
Image.MAX_IMAGE_PIXELS = None
SRC = "data/galactic_center_125/mosaic_12p5.jpg"
GAIA = "data/gaia/gaia_dr3_gc.csv"
OUT = "outputs/plate_hires"
L0, B0 = 359.9442, -0.0462


def gtangent(l, b, l0=L0, b0=B0):
    l, b, l0, b0 = map(np.radians, (l, b, l0, b0)); dl = ((l - l0 + np.pi) % (2 * np.pi)) - np.pi
    c = np.sin(b0) * np.sin(b) + np.cos(b0) * np.cos(b) * np.cos(dl)
    return (np.degrees(np.cos(b) * np.sin(dl) / c) * 3600,
            np.degrees((np.cos(b0) * np.sin(b) - np.sin(b0) * np.cos(b) * np.cos(dl)) / c) * 3600)


def detect_blue(min_lum=170, blue_ratio=0.95):
    path = f"{OUT}/blue_detections.csv"
    if os.path.exists(path):
        return pd.read_csv(path)
    rgb = np.asarray(Image.open(SRC).convert("RGB")); h, w, _ = rgb.shape
    rows = []; T, pad = 2048, 40
    for y0 in range(0, h, T):
        for x0 in range(0, w, T):
            ya, xa = max(y0 - pad, 0), max(x0 - pad, 0)
            t = rgb[ya:min(y0 + T + pad, h), xa:min(x0 + T + pad, w)].astype(np.float32)
            if (t.mean(2) > 6).mean() < 0.3:
                continue
            sm = np.stack([ndi.gaussian_filter(t[..., c], 1.0) for c in range(3)], -1)
            lum = sm.mean(2)
            mx = (lum == ndi.maximum_filter(lum, 9)) & (lum > min_lum) & (sm[..., 2] > blue_ratio * sm[..., 0])
            for y, x in zip(*np.nonzero(mx)):
                gy, gx = y + ya, x + xa
                if y0 <= gy < y0 + T and x0 <= gx < x0 + T:
                    rows.append((gx, gy, lum[y, x], sm[y, x, 2] / (sm[y, x, 0] + 1)))
    df = pd.DataFrame(rows, columns=["x", "y", "lum", "b_over_r"])
    valid = ndi.binary_erosion(ndi.binary_fill_holes(ndi.binary_opening(rgb.mean(2) > 6, iterations=2)), iterations=40)
    df = df[valid[df.y.astype(int), df.x.astype(int)]].reset_index(drop=True)
    df.to_csv(path, index=False)
    return df


def pairs(xy, dmin, dmax):
    tree = cKDTree(xy); P = tree.query_pairs(dmax, output_type="ndarray")
    v = xy[P[:, 1]] - xy[P[:, 0]]; d = np.hypot(v[:, 0], v[:, 1]); m = d >= dmin
    return P[m], v[m], d[m]


def vote(img_xy, gaia_xy, dmin, dmax, s_lo, s_hi):
    """gaia_xy em arcsec (xi, eta); img_xy em px (y para baixo). Retorna histograma (paridade, theta, escala)."""
    Pi, vi, di = pairs(img_xy, dmin, dmax)
    Pg, vg, dg = pairs(gaia_xy, dmin * s_lo, dmax * s_hi)
    order = np.argsort(dg); dg_s = dg[order]
    th_edges = np.arange(-180, 180.01, 0.25); s_edges = np.arange(s_lo, s_hi + 1e-9, 0.004)
    H = {1: np.zeros((len(th_edges) - 1, len(s_edges) - 1)), -1: np.zeros((len(th_edges) - 1, len(s_edges) - 1))}
    ang_i = np.degrees(np.arctan2(-vi[:, 1], vi[:, 0]))  # y para cima
    for k in range(len(di)):
        lo = np.searchsorted(dg_s, di[k] * s_lo); hi = np.searchsorted(dg_s, di[k] * s_hi)
        if hi <= lo:
            continue
        sel = order[lo:hi]; s = dg[sel] / di[k]
        for par in (1, -1):  # paridade: espelha xi
            ang_g = np.degrees(np.arctan2(vg[sel, 1], par * vg[sel, 0]))
            th = (ang_g - ang_i[k] + 180) % 360 - 180
            hh, _, _ = np.histogram2d(th, s, bins=(th_edges, s_edges)); H[par] += hh
    return H, th_edges, s_edges


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=1200)
    ap.add_argument("--dmin", type=float, default=300)
    ap.add_argument("--dmax", type=float, default=900)
    ap.add_argument("--gmax", type=float, default=15.0)
    ap.add_argument("--bprp-max", type=float, default=1.3)
    ap.add_argument("--scale-range", type=float, nargs=2, default=[0.80, 0.96])
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True); t0 = time.time()
    det = detect_blue().sort_values("lum", ascending=False).head(a.nmax).reset_index(drop=True)
    print(f"estrelas azuis detectadas: usando {len(det)} ({time.time()-t0:.0f}s)", flush=True)
    g = pd.read_csv(GAIA)
    gg = g[(g.phot_g_mean_mag < a.gmax) & (g.bp_rp < a.bprp_max)].reset_index(drop=True)
    gc = SkyCoord(gg.ra.to_numpy() * u.deg, gg.dec.to_numpy() * u.deg).galactic
    xi, eta = gtangent(gc.l.deg, gc.b.deg)
    # limita o Gaia a uma area compativel com o mosaico (~3,4 x 3,4 graus, folga)
    m = (np.abs(xi) < 1.9 * 3600) & (np.abs(eta) < 1.9 * 3600)
    gxy = np.column_stack([xi[m], eta[m]]); print(f"gaia azul no campo: {len(gxy)}", flush=True)
    ixy = det[["x", "y"]].to_numpy()
    H, th_e, s_e = vote(ixy, gxy, a.dmin, a.dmax, *a.scale_range)
    for par, h in H.items():
        k = np.unravel_index(np.argmax(h), h.shape); z = (h[k] - h.mean()) / h.std()
        print(f"paridade {par}: pico={h[k]:.0f} theta={th_e[k[0]]:.2f} escala={s_e[k[1]]:.3f} z={z:.1f}", flush=True)
    best = max(H.items(), key=lambda kv: kv[1].max())
    par, h = best; k = np.unravel_index(np.argmax(h), h.shape)
    th = th_e[k[0]] + 0.125; sc = s_e[k[1]] + 0.002
    json.dump(dict(parity=par, theta=float(th), scale=float(sc), peak=float(h[k]), z=float((h[k] - h.mean()) / h.std()),
                   n_img=len(ixy), n_gaia=len(gxy)), open(f"{OUT}/pairs_report.json", "w"), indent=1)
    np.save(f"{OUT}/pairs_gaia_xy.npy", gxy)
    print(f"melhor: paridade {par} theta={th:.2f} escala={sc:.4f} ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
