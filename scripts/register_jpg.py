"""STATUS: so localiza o retalho grosseiramente (ver docs/VALIDACAO.md); rotacao e escala NAO sao determinadas.

Registra o mosaico JPG 12,5% no catalogo Roman (que tem RA/Dec): onde esta o retalho de 4 skycells dentro do JPG?

Metodo: raster da densidade de fontes F158 do catalogo (quadro galactico, disco de --radius arcmin) vs luminancia do JPG
numa janela em torno de Sgr A*; correlacao cruzada normalizada COM MASCARA (FFT) sobre paridade x rotacao x escala.
Ajuda de contexto: poeira (lanes escuras) aparece nos dois. Significancia = pico vs distribuicao do mapa de correlacao.
Saida: outputs/register/register_report.json (afim pixel-JPG <- (xi,eta) arcsec galactico), register_ncc.png
Uso: python scripts/register_jpg.py [--radius 4]
"""
import argparse, json, os, time
import numpy as np, pandas as pd
from PIL import Image
from scipy import ndimage as ndi
from scipy.signal import fftconvolve
Image.MAX_IMAGE_PIXELS = None
SRC = "data/galactic_center_125/mosaic_12p5.jpg"
OUT = "outputs/register"
DS = 2  # downsample do JPG


def gtan(l, b, l0, b0):
    l, b, l0, b0 = map(np.radians, (l, b, l0, b0)); dl = ((l - l0 + np.pi) % (2 * np.pi)) - np.pi
    c = np.sin(b0) * np.sin(b) + np.cos(b0) * np.cos(b) * np.cos(dl)
    return (np.degrees(np.cos(b) * np.sin(dl) / c) * 3600, np.degrees((np.cos(b0) * np.sin(b) - np.sin(b0) * np.cos(b) * np.cos(dl)) / c) * 3600)


def template(xi, eta, par, th, sc, R_arcsec, sigma_px=1.5, w=None):
    """Raster da densidade de fontes; origem no centro. Retorna (T, M) com mascara de disco."""
    c, s_ = np.cos(np.radians(th)), np.sin(np.radians(th))
    u = par * xi * c - eta * s_; v = par * xi * s_ + eta * c
    pxs = DS * sc; R = int(np.ceil(R_arcsec / pxs)); n = 2 * R + 1
    px = np.round(u / pxs).astype(int) + R; py = np.round(-v / pxs).astype(int) + R
    ok = (px >= 0) & (px < n) & (py >= 0) & (py < n)
    T = np.bincount(py[ok] * n + px[ok], weights=None if w is None else w[ok], minlength=n * n).reshape(n, n).astype(np.float32)
    T = ndi.gaussian_filter(T, sigma_px)
    T = np.log1p(T * 30) if w is None else np.log1p(T / (np.median(T[T > 0]) * 0.5))
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]; M = (xx ** 2 + yy ** 2 <= R ** 2).astype(np.float32)
    return T, M


def masked_ncc(S, T, M):
    n = M.sum(); T0 = (T - (T * M).sum() / n) * M
    num = fftconvolve(S, T0[::-1, ::-1], mode="valid")
    sM = fftconvolve(S, M[::-1, ::-1], mode="valid"); sS2 = fftconvolve(S * S, M[::-1, ::-1], mode="valid")
    den = np.sqrt(np.maximum(sS2 - sM ** 2 / n, 1e-6)) * np.sqrt((T0 ** 2).sum())
    return num / den


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--radius", type=float, default=4.0)
    ap.add_argument("--weight", choices=["count", "flux"], default="count")
    ap.add_argument("--guess", type=float, nargs=2, default=[4795, 8440]); ap.add_argument("--half", type=int, default=1300)
    a = ap.parse_args(); os.makedirs(OUT, exist_ok=True); t0 = time.time()
    d = pd.read_parquet("outputs/catalog/gc_multiband_v1.parquet", columns=["l", "b", "is_extended", "psf_flux"])
    l = ((d.l.to_numpy() + 180) % 360) - 180; b = d.b.to_numpy(); l0, b0 = np.median(l), np.median(b)
    xi, eta = gtan(l, b, l0, b0); R_as = a.radius * 60
    wf = np.nan_to_num(np.clip(d.psf_flux.to_numpy(), 0, None)) if a.weight == "flux" else None
    m = np.hypot(xi, eta) < R_as * 1.05; xi, eta = xi[m], eta[m]; wf = None if wf is None else wf[m]
    gx, gy = a.guess; x0, y0 = int(gx - a.half), int(gy - a.half)
    im = Image.open(SRC).convert("L").crop((x0, y0, x0 + 2 * a.half, y0 + 2 * a.half))
    S = np.asarray(im, dtype=np.float32); S = S[:S.shape[0] // DS * DS, :S.shape[1] // DS * DS].reshape(S.shape[0] // DS, DS, S.shape[1] // DS, DS).mean((1, 3))
    S = np.log1p(ndi.gaussian_filter(S, 1.5))
    print(f"catalogo: {len(xi)} fontes no disco | centro l={l0:.4f} b={b0:.4f} | busca {S.shape} ({time.time()-t0:.0f}s)", flush=True)
    best = (-9, None); allres = []
    for par in (1, -1):
        for th in np.arange(-12, 12.1, 1.0):
            for sc in np.arange(0.84, 0.935, 0.015):
                T, M = template(xi, eta, par, th, sc, R_as, w=wf)
                N = masked_ncc(S, T, M); k = np.unravel_index(np.argmax(N), N.shape)
                allres.append((par, th, sc, N[k], k[0], k[1]))
                if N[k] > best[0]: best = (N[k], dict(par=par, th=float(th), sc=float(sc), k=k, R=(T.shape[0] - 1) // 2, N=N))
    allres = pd.DataFrame(allres, columns=["par", "th", "sc", "ncc", "row", "col"]).sort_values("ncc", ascending=False)
    print(allres.head(8).round(3).to_string(), f"\n({time.time()-t0:.0f}s)", flush=True)
    r = best[1]; N = r["N"]
    # refinamento fino em torno do melhor
    rb = (-9, None)
    for th in np.arange(r["th"] - 1, r["th"] + 1.01, 0.25):
        for sc in np.arange(r["sc"] - 0.015, r["sc"] + 0.0151, 0.005):
            T, M = template(xi, eta, r["par"], th, sc, R_as, w=wf); N2 = masked_ncc(S, T, M); k = np.unravel_index(np.argmax(N2), N2.shape)
            if N2[k] > rb[0]: rb = (N2[k], dict(par=r["par"], th=float(th), sc=float(sc), k=k, R=(T.shape[0] - 1) // 2, N=N2))
    r = rb[1]; N = r["N"]; k = r["k"]
    mask = np.ones_like(N, bool); mask[max(k[0] - 40, 0):k[0] + 40, max(k[1] - 40, 0):k[1] + 40] = False
    z = (N[k] - N[mask].mean()) / N[mask].std()
    # centro do disco no JPG (pixels em resolucao total)
    cy = (k[0] + r["R"]) * DS + y0; cx = (k[1] + r["R"]) * DS + x0
    others = allres[(allres.par != r["par"]) | (abs(allres.th - r["th"]) > 3) | (abs(allres.sc - r["sc"]) > 0.03)]
    rep = dict(ncc_peak=float(N[k]), z_vs_map=float(z), best_other_hypothesis_ncc=float(others.ncc.max()), parity=r["par"], theta_deg=r["th"],
               scale_arcsec_px=r["sc"], center_jpg_xy=[float(cx), float(cy)], l0=float(l0), b0=float(b0), radius_arcmin=a.radius)
    json.dump(rep, open(f"{OUT}/register_report.json", "w"), indent=1); print(json.dumps(rep, indent=1))
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    T, M = template(xi, eta, r["par"], r["th"], r["sc"], R_as, w=wf)
    fig, ax = plt.subplots(1, 3, figsize=(15, 5)); ax[0].imshow(S, cmap="gray"); ax[0].set_title("JPG (log lum)")
    ax[0].plot(k[1] + r["R"], k[0] + r["R"], "r+", ms=15)
    ax[1].imshow(N, cmap="viridis"); ax[1].set_title(f"NCC (pico {N[k]:.2f}, z={z:.1f})")
    ax[2].imshow(T * M, cmap="gray"); ax[2].set_title("catálogo F158 (densidade)"); fig.tight_layout(); fig.savefig(f"{OUT}/register_ncc.png", dpi=80)


if __name__ == "__main__":
    main()
