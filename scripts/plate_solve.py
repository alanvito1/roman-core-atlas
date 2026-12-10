"""STATUS: NAO CONVERGIU no mosaico JPG de 3617x4000 (ver docs/VALIDACAO.md). Nao use o WCS gerado sem checar a
significancia do teste nulo impressa no final (>~8 sigma e escala/deslocamento longe das bordas da busca).

Plate solve do mosaico JPG (3617x4000) contra o Gaia DR3 -> WCS aproximado + catalogo com RA/Dec.

Ideia: as imagens publicas nao tem WCS. Sabemos centro (RA/Dec) e escala ~2,97"/px (0,11"/px * 26,96).
1) detecta estrelas no mosaico; 2) busca por correlacao FFT sobre (paridade, rotacao, escala, deslocamento)
entre grade de estrelas detectadas e grade de estrelas Gaia projetadas; 3) refina com ajuste afim iterativo
(pares mutuamente mais proximos, sigma-clipping); 4) valida com teste nulo (Gaia deslocado).
Saidas (outputs/plate/): detections.csv, wcs.json, wcs.hdr, matches.csv, solve_report.json
Uso: python scripts/plate_solve.py [--ntop 4000]
"""
import argparse, json, os, time
import numpy as np, pandas as pd
from PIL import Image
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
Image.MAX_IMAGE_PIXELS = None
SRC = "data/galactic_center/galactic-center_mosaic_STScI-01M91239P2E7R443PXVB8R7Y3H.jpg"
GAIA = "data/gaia/gaia_dr3_gc.csv"
OUT = "outputs/plate"
RA0, DEC0 = 266.41683, -29.00781


def tangent(ra, dec, ra0=RA0, dec0=DEC0):
    """Projecao gnomonica -> (xi, eta) em arcsec (xi = leste, eta = norte)."""
    r, d, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    xi = np.cos(d) * np.sin(r - r0) / c
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / c
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600


def detect_stars():
    path = f"{OUT}/detections.csv"
    if os.path.exists(path):
        return pd.read_csv(path)
    from photutils.background import Background2D, MedianBackground
    from photutils.detection import DAOStarFinder
    from astropy.stats import sigma_clipped_stats
    rgb = np.asarray(Image.open(SRC).convert("RGB"), dtype=np.float32)
    lum = rgb.mean(2)
    valid = ndi.binary_erosion(ndi.binary_fill_holes(ndi.binary_opening(lum > 6, iterations=2)), iterations=6)
    bkg = Background2D(lum, (64, 64), filter_size=(3, 3), bkg_estimator=MedianBackground(), mask=~valid)
    sub = np.where(valid, lum - bkg.background, 0)
    _, _, std = sigma_clipped_stats(sub[valid], sigma=3)
    t = DAOStarFinder(threshold=6 * std, fwhm=3.0, sharpness_range=(0.2, 1.5), roundness_range=(-0.8, 0.8))(sub, mask=~valid)
    df = t.to_pandas()[["x_centroid", "y_centroid", "peak", "flux", "sharpness"]]
    df.to_csv(path, index=False)
    return df


def coarse_search(det, gaia_xi, gaia_eta, shape, B=24, scales=None, thetas=None):
    h, w = shape
    nx, ny = int(w // B) + 1, int(h // B) + 1
    dx, dy = det["x_centroid"].to_numpy(), det["y_centroid"].to_numpy()
    D = np.bincount((dy // B).astype(int) * nx + (dx // B).astype(int), minlength=nx * ny).reshape(ny, nx).astype(float)
    D = ndi.gaussian_filter(D, 0.8); D -= D.mean(); FD = np.fft.rfft2(D)
    best = (-1, None)
    scales = np.arange(2.80, 3.16, 0.015) if scales is None else scales
    thetas = np.arange(0, 360, 0.5) if thetas is None else thetas
    cx, cy = w / 2, h / 2
    for par in (1, -1):
        for th in np.radians(thetas):
            c, s_ = np.cos(th), np.sin(th)
            u = par * gaia_xi * c - gaia_eta * s_   # rotacao (+ paridade) em arcsec
            v = par * gaia_xi * s_ + gaia_eta * c
            for sc in scales:
                px = cx + u / sc; py = cy - v / sc
                m = (px >= -w * .6) & (px < w * 1.6) & (py >= -h * .6) & (py < h * 1.6)
                # grade maior (com folga) para permitir deslocamento
                gi = ((py[m] + h * .6) // B).astype(int) * (nx + int(1.2 * w / B) + 1) + ((px[m] + w * .6) // B).astype(int)
                G = np.bincount(gi, minlength=(ny + int(1.2 * h / B) + 1) * (nx + int(1.2 * w / B) + 1)).reshape(
                    ny + int(1.2 * h / B) + 1, nx + int(1.2 * w / B) + 1).astype(float)
                G = ndi.gaussian_filter(G, 0.8); G -= G.mean()
                # correlacao cruzada via FFT (G e maior que D: zero-pad D)
                Dp = np.zeros_like(G); Dp[:ny, :nx] = D
                C = np.fft.irfft2(np.fft.rfft2(G) * np.conj(np.fft.rfft2(Dp)), s=G.shape)
                k = np.argmax(C); z = (C.flat[k] - C.mean()) / C.std()
                if z > best[0]:
                    jy, jx = np.unravel_index(k, C.shape)
                    # D(x) ~ G(x + shift): detecao em (x,y) corresponde a Gaia em x + jx*B - 0.6 w ...
                    best = (z, dict(parity=par, theta=float(np.degrees(th)), scale=float(sc), shift_x=float(jx * B - w * .6),
                                    shift_y=float(jy * B - h * .6)))
    return best


def refine(det, ra, dec, par, theta, scale, shx, shy, shape, tols=(16, 10, 6, 4, 3)):
    h, w = shape
    xi, eta = tangent(ra, dec)
    th = np.radians(theta); c, s_ = np.cos(th), np.sin(th)
    u = par * xi * c - eta * s_; v = par * xi * s_ + eta * c
    # modelo inicial pix = center + [u/sc, -v/sc] - shift   (shift vem da correlacao: G(x+shift) ~ D(x))
    A = np.array([[par * c, -s_], [-par * s_, -c]]) / scale   # pix = A @ [xi, eta] + t  (inclui flip de y)
    t = np.array([w / 2 - shx, h / 2 - shy])
    dxy = det[["x_centroid", "y_centroid"]].to_numpy(); tree = cKDTree(dxy)
    for tol in tols:
        P = (A @ np.vstack([xi, eta])).T + t
        inside = (P[:, 0] > 0) & (P[:, 0] < w) & (P[:, 1] > 0) & (P[:, 1] < h)
        d, j = tree.query(P[inside], distance_upper_bound=tol)
        idx = np.where(inside)[0]; ok = np.isfinite(d)
        gi, dj = idx[ok], j[ok]
        # mutuamente mais proximos
        X = np.column_stack([xi[gi], eta[gi], np.ones(len(gi))])
        for _ in range(4):
            coef, *_ = np.linalg.lstsq(X, dxy[dj], rcond=None)
            res = np.linalg.norm(X @ coef - dxy[dj], axis=1)
            keep = res < max(2.5 * np.median(res), 0.8)
            X, gi, dj = X[keep], gi[keep], dj[keep]
            if keep.all():
                break
        A = coef[:2].T; t = coef[2]
        yield dict(tol=tol, n_matched=int(len(gi)), rms_px=float(np.sqrt(np.mean(res[keep] ** 2))), A=A.copy(), t=t.copy(), gi=gi.copy(), dj=dj.copy())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-peak", type=float, default=190, help="so detecoes de alto contraste (estrelas isoladas reais)")
    ap.add_argument("--scale-range", type=float, nargs=2, default=[2.8, 3.5])
    ap.add_argument("--gmax-refine", type=float, default=16.0)
    ap.add_argument("--gmax-coarse", type=float, default=15.5)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    det = detect_stars(); h, w = 4000, 3617
    print(f"deteccoes: {len(det)} ({time.time()-t0:.0f}s)", flush=True)
    g = pd.read_csv(GAIA); print("gaia:", len(g), flush=True)
    top = det[det.peak >= a.min_peak].reset_index(drop=True)
    print("detecoes de alto contraste:", len(top), flush=True)
    gb = g[g.phot_g_mean_mag < a.gmax_coarse]
    xi, eta = tangent(gb.ra.to_numpy(), gb.dec.to_numpy())
    z, best = coarse_search(top, xi, eta, (h, w), scales=np.arange(a.scale_range[0], a.scale_range[1], 0.02))
    print(f"busca grossa: z={z:.1f} {best} ({time.time()-t0:.0f}s)", flush=True)
    last = None
    gr = g[g.phot_g_mean_mag < a.gmax_refine].reset_index(drop=True)
    for r in refine(top, gr.ra.to_numpy(), gr.dec.to_numpy(), best["parity"], best["theta"], best["scale"],
                    best["shift_x"], best["shift_y"], (h, w)):
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items() if k in ("tol", "n_matched", "rms_px")}, flush=True)
        last = r
    A, t = last["A"], last["t"]
    # teste nulo: desloca o Gaia (em pixels) por 100-400 px e conta casamentos na mesma tolerancia
    xg, eg = tangent(gr.ra.to_numpy(), gr.dec.to_numpy()); Pg = (A @ np.vstack([xg, eg])).T + t
    tree = cKDTree(top[["x_centroid", "y_centroid"]].to_numpy()); rng = np.random.default_rng(0)
    def nmatch(P):
        ins = (P[:, 0] > 0) & (P[:, 0] < w) & (P[:, 1] > 0) & (P[:, 1] < h)
        return int(np.isfinite(tree.query(P[ins], distance_upper_bound=last["tol"])[0]).sum())
    real = nmatch(Pg)
    nulls = [nmatch(Pg + rng.uniform(100, 400, 2) * rng.choice([-1, 1], 2)) for _ in range(60)]
    print(f"casamentos reais={real}  nulo={np.mean(nulls):.0f}+-{np.std(nulls):.0f}  significancia={(real-np.mean(nulls))/max(np.std(nulls),1):.1f} sigma", flush=True)
    det_sc = 1 / np.sqrt(abs(np.linalg.det(A)))
    # WCS TAN: crpix = pixel de (RA0,DEC0) (1-based); cd = inv(A) em graus/pixel
    cd = np.linalg.inv(A) / 3600.0
    wcs = dict(crval1=RA0, crval2=DEC0, crpix1=float(t[0] + 1), crpix2=float(t[1] + 1),
               cd1_1=float(cd[0, 0]), cd1_2=float(cd[0, 1]), cd2_1=float(cd[1, 0]), cd2_2=float(cd[1, 1]),
               ctype1="RA---TAN", ctype2="DEC--TAN")
    json.dump(wcs, open(f"{OUT}/wcs.json", "w"), indent=1)
    rep = dict(null_mean=float(np.mean(nulls)), null_std=float(np.std(nulls)), real_matches_tol=real, n_detections_used=len(top), coarse=best, coarse_z=float(z), scale_arcsec_px=float(det_sc), n_matched=last["n_matched"],
               rms_px=last["rms_px"], rms_arcsec=last["rms_px"] * det_sc, det_A=float(np.linalg.det(A)), A=A.tolist(), t=t.tolist())
    json.dump(rep, open(f"{OUT}/solve_report.json", "w"), indent=1)
    pd.DataFrame(dict(gaia_idx=last["gi"], det_idx=last["dj"])).to_csv(f"{OUT}/matches.csv", index=False)
    print(json.dumps({k: v for k, v in rep.items() if k not in ("A", "t", "coarse")}, indent=1), f"({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
