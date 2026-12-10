"""STATUS: NAO CONVERGIU (ver docs/VALIDACAO.md, tentativas 4-6). Nao use sem checar o teste nulo.

Plate solve (quadro GALACTICO: o mosaico tem o plano da Via Lactea na horizontal, l crescendo p/ esquerda)
do mosaico 12,5% (12188x13478, ~0,88"/px) contra o Gaia DR3 -> WCS + teste nulo.

Reaproveita tangent/coarse_search/refine de plate_solve.py. A diferenca: estrelas aqui sao resolvidas, entao
detectamos maximos locais da luminancia suavizada (por tiles) e usamos so as mais brilhantes para a busca grossa;
o refinamento usa um corte mais fundo. Saidas em outputs/plate_hires/.
Uso: python scripts/plate_solve_hires.py [--nbright 6000] [--gmax-coarse 12.5] [--gmax-refine 15]
"""
import argparse, json, os, sys, time
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from PIL import Image
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(__file__))
import plate_solve  # noqa: E402
from plate_solve import coarse_search, refine  # noqa: E402
L0, B0 = 359.9442, -0.0462  # Sgr A* em coordenadas galacticas


def gtangent(l, b, l0=L0, b0=B0):
    """Projecao gnomonica galactica -> (xi, eta) em arcsec (xi = +l, eta = +b)."""
    l, b, l0, b0 = map(np.radians, (l, b, l0, b0)); dl = ((l - l0 + np.pi) % (2 * np.pi)) - np.pi
    c = np.sin(b0) * np.sin(b) + np.cos(b0) * np.cos(b) * np.cos(dl)
    return (np.degrees(np.cos(b) * np.sin(dl) / c) * 3600,
            np.degrees((np.cos(b0) * np.sin(b) - np.sin(b0) * np.cos(b) * np.cos(dl)) / c) * 3600)


plate_solve.tangent = gtangent  # refine() usa a projecao do modulo; aqui o quadro e galactico
tangent = gtangent
Image.MAX_IMAGE_PIXELS = None
SRC = "data/galactic_center_125/mosaic_12p5.jpg"
GAIA = "data/gaia/gaia_dr3_gc.csv"
OUT = "outputs/plate_hires"


def detect(max_n=60000):
    path = f"{OUT}/detections.csv"
    if os.path.exists(path):
        return pd.read_csv(path)
    rgb = np.asarray(Image.open(SRC).convert("RGB"))
    h, w, _ = rgb.shape
    lum = rgb.astype(np.float32).mean(2); del rgb
    rows = []; T, pad = 2048, 40
    for y0 in range(0, h, T):
        for x0 in range(0, w, T):
            ya, xa = max(y0 - pad, 0), max(x0 - pad, 0)
            tile = lum[ya:min(y0 + T + pad, h), xa:min(x0 + T + pad, w)]
            if (tile > 6).mean() < 0.3:
                continue
            sm = ndi.gaussian_filter(tile, 1.0)
            bg = ndi.uniform_filter(ndi.median_filter(sm[::4, ::4], 5), 9)
            bg = ndi.zoom(bg, 4, order=1)[:sm.shape[0], :sm.shape[1]]
            con = sm - bg
            mx = (sm == ndi.maximum_filter(sm, 9)) & (con > 25) & (tile > 6)
            ys, xs = np.nonzero(mx)
            for y, x in zip(ys, xs):
                gy, gx = y + ya, x + xa
                if y0 <= gy < y0 + T and x0 <= gx < x0 + T:
                    rows.append((gx, gy, sm[y, x], con[y, x]))
    df = pd.DataFrame(rows, columns=["x_centroid", "y_centroid", "peak", "contrast"])
    # descarta bordas do mosaico (area preta): exige vizinhanca valida
    valid = ndi.binary_erosion(ndi.binary_fill_holes(ndi.binary_opening(lum > 6, iterations=2)), iterations=40)
    inside = valid[df.y_centroid.astype(int), df.x_centroid.astype(int)]
    df = df[inside].sort_values("contrast", ascending=False).head(max_n).reset_index(drop=True)
    df.to_csv(path, index=False)
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nbright", type=int, default=6000)
    ap.add_argument("--scale-range", type=float, nargs=2, default=[0.84, 0.93])
    ap.add_argument("--theta-step", type=float, default=0.2)
    ap.add_argument("--theta-max", type=float, default=10.0)
    ap.add_argument("--gmax-coarse", type=float, default=12.5)
    ap.add_argument("--gmax-refine", type=float, default=15.0)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    det = detect(); h, w = 13478, 12188
    print(f"deteccoes: {len(det)} ({time.time()-t0:.0f}s)", flush=True)
    g = pd.read_csv(GAIA)
    gc = SkyCoord(g.ra.to_numpy() * u.deg, g.dec.to_numpy() * u.deg).galactic
    g["ra"], g["dec"] = gc.l.deg, gc.b.deg  # a partir daqui "ra/dec" = l/b
    top = det.head(a.nbright).reset_index(drop=True)
    gb = g[g.phot_g_mean_mag < a.gmax_coarse]
    print(f"coarse: {len(top)} deteccoes x {len(gb)} Gaia G<{a.gmax_coarse}", flush=True)
    xi, eta = tangent(gb.ra.to_numpy(), gb.dec.to_numpy())
    z, best = coarse_search(top, xi, eta, (h, w), B=80, scales=np.arange(a.scale_range[0], a.scale_range[1], 0.004),
                            thetas=np.arange(-a.theta_max, a.theta_max, a.theta_step))
    print(f"busca grossa: z={z:.1f} {best} ({time.time()-t0:.0f}s)", flush=True)
    gr = g[g.phot_g_mean_mag < a.gmax_refine].reset_index(drop=True)
    last = None
    for r in refine(top, gr.ra.to_numpy(), gr.dec.to_numpy(), best["parity"], best["theta"], best["scale"],
                    best["shift_x"], best["shift_y"], (h, w), tols=(60, 40, 25, 15, 10, 6)):
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items() if k in ("tol", "n_matched", "rms_px")}, flush=True)
        last = r
    A, t = last["A"], last["t"]
    xg, eg = tangent(gr.ra.to_numpy(), gr.dec.to_numpy()); Pg = (A @ np.vstack([xg, eg])).T + t
    tree = cKDTree(top[["x_centroid", "y_centroid"]].to_numpy()); rng = np.random.default_rng(0)

    def nmatch(P):
        ins = (P[:, 0] > 0) & (P[:, 0] < w) & (P[:, 1] > 0) & (P[:, 1] < h)
        return int(np.isfinite(tree.query(P[ins], distance_upper_bound=last["tol"])[0]).sum())
    real = nmatch(Pg)
    nulls = [nmatch(Pg + rng.uniform(300, 1200, 2) * rng.choice([-1, 1], 2)) for _ in range(60)]
    sig = (real - np.mean(nulls)) / max(np.std(nulls), 1)
    print(f"casamentos reais={real}  nulo={np.mean(nulls):.0f}+-{np.std(nulls):.0f}  significancia={sig:.1f} sigma", flush=True)
    sc = 1 / np.sqrt(abs(np.linalg.det(A))); cd = np.linalg.inv(A) / 3600.0
    wcs = dict(crval1=L0, crval2=B0, crpix1=float(t[0] + 1), crpix2=float(t[1] + 1),
               cd1_1=float(cd[0, 0]), cd1_2=float(cd[0, 1]), cd2_1=float(cd[1, 0]), cd2_2=float(cd[1, 1]),
               ctype1="GLON-TAN", ctype2="GLAT-TAN")
    rep = dict(significance_sigma=float(sig), real=real, null_mean=float(np.mean(nulls)), null_std=float(np.std(nulls)),
               coarse_z=float(z), coarse=best, scale_arcsec_px=float(sc), n_matched=last["n_matched"],
               rms_px=last["rms_px"], rms_arcsec=last["rms_px"] * sc, A=A.tolist(), t=t.tolist(), wcs=wcs)
    json.dump(rep, open(f"{OUT}/solve_report.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in rep.items() if k not in ("A", "t", "wcs")}, indent=1), f"({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
