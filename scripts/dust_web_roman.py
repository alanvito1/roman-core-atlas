"""Dust filament extraction (Frangi + hysteresis + skeleton, same recipe as dust_web.py) on the Roman data
with WCS: (A) F158 source density field and (B) reddening field (F158-F213 color), in cells of --cell arcsec.
Compares against controls: (1) Poisson over a smooth density (no filaments) and (2) random-phase surrogates of the
field itself (same power spectrum). Measures skeleton, components, junctions/1000 px and orientation relative to the
Galactic plane (x axis of the l,b frame). Outputs: outputs/dust_roman/*.csv, docs/img/dust_web_roman.png. Usage: python scripts/dust_web_roman.py
"""
import argparse, os
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from skimage.filters import frangi, apply_hysteresis_threshold
from skimage.morphology import skeletonize, remove_small_objects
from skimage.feature import hessian_matrix
import sys; sys.path.insert(0, os.path.dirname(__file__))
from register_jpg import gtan
OUT = "outputs/dust_roman"


def norm_blur(x, m, s):  # masked low-pass (normalized convolution)
    return ndi.gaussian_filter(np.where(m, x, 0.0), s) / np.maximum(ndi.gaussian_filter(m.astype(float), s), 1e-3)


def fields(cell, min_col, maxmag):
    d = pd.read_parquet("outputs/catalog/gc_multiband_v1.parquet")
    d = d[~d.is_extended]
    l = ((d.l.to_numpy() + 180) % 360) - 180; xi, eta = gtan(l, d.b.to_numpy(), np.median(l), np.median(d.b))
    nx = int(np.ceil((xi.max() - xi.min()) / cell)) + 1; ny = int(np.ceil((eta.max() - eta.min()) / cell)) + 1
    ix = ((xi - xi.min()) / cell).astype(int); iy = ((eta - eta.min()) / cell).astype(int)
    C = np.bincount(iy * nx + ix, minlength=nx * ny).reshape(ny, nx).astype(float)
    valid0 = ndi.binary_fill_holes(ndi.binary_opening(ndi.gaussian_filter(C, 2) > 0.3 * np.median(C[C > 0]), iterations=2))
    g = (d.ab_f158 < maxmag) & (d.aberr_f158 < .1) & (d.aberr_f213 < .1) & d.col_f158_f213.notna()
    ixc, iyc, col = ix[g.to_numpy()], iy[g.to_numpy()], d.col_f158_f213.to_numpy()[g.to_numpy()]
    Cc = np.bincount(iyc * nx + ixc, minlength=nx * ny).reshape(ny, nx).astype(float)
    Sc = np.bincount(iyc * nx + ixc, weights=col, minlength=nx * ny).reshape(ny, nx)
    return C, Cc, Sc, valid0


def make_D(kind, C, Cc, Sc, valid0, sm):
    if kind == "density":
        L = np.log(ndi.gaussian_filter(C, sm) + 0.5); D = -(L - norm_blur(L, valid0, 20))  # dust = positive
    else:
        num, den = ndi.gaussian_filter(Sc, 2 * sm), ndi.gaussian_filter(Cc, 2 * sm)
        col = np.where(den > 1.0, num / np.maximum(den, 1e-6), np.nan); m = valid0 & np.isfinite(col)
        col = np.where(m, col, 0); D = col - norm_blur(col, m, 20)  # dust = redder = positive
        valid0 = m
    return np.where(valid0, D, 0.0), valid0


def web_stats(D, valid0, erode, sig=(2, 3, 5, 8), minobj=40, minc=25):
    valid = ndi.binary_erosion(valid0, iterations=erode)
    F = frangi(D, sigmas=list(sig), black_ridges=False); F[~valid] = 0
    lo, hi = np.percentile(F[valid], 93), np.percentile(F[valid], 99)
    skel = skeletonize(remove_small_objects(apply_hysteresis_threshold(F, lo, hi), minobj)) & valid
    nb = ndi.convolve(skel.astype(np.uint8), np.ones((3, 3), np.uint8), mode="constant") - 1
    jl, jn = ndi.label(ndi.binary_dilation(skel & (nb >= 3), iterations=2))
    cl, cn = ndi.label(skel, structure=np.ones((3, 3))); sizes = np.bincount(cl.ravel())[1:]
    Hrr, Hrc, Hcc = hessian_matrix(D, sigma=3, order="rc")
    rd = (np.degrees(0.5 * np.arctan2(2 * Hrc, Hcc - Hrr) + np.pi / 2) % 180)[skel]
    h, _ = np.histogram(rd, bins=9, range=(0, 180)); chi2 = float(((h - h.mean()) ** 2 / max(h.mean(), 1e-9)).sum())
    return dict(valid_px=int(valid.sum()), skel_px=int(skel.sum()), skel_per_1000_valid=1000 * skel.sum() / valid.sum(), comps_ge=int((sizes >= minc).sum()),
                longest=int(sizes.max()) if len(sizes) else 0, junctions=int(jn), junc_per_1000_skel=1000 * jn / max(skel.sum(), 1),
                orient_chi2=chi2, frac_near_plane=float(((rd < 30) | (rd > 150)).mean()) if len(rd) else np.nan), skel, rd


def surrogate(D, valid0, rng):
    x = np.where(valid0, D - D[valid0].mean(), 0.0); Fx = np.fft.rfft2(x); ph = np.angle(np.fft.rfft2(rng.standard_normal(x.shape)))
    s = np.fft.irfft2(np.abs(Fx) * np.exp(1j * ph), s=x.shape); return np.where(valid0, s * (x[valid0].std() / s[valid0].std()), 0.0)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cell", type=float, default=3.0); ap.add_argument("--nsur", type=int, default=30)
    ap.add_argument("--maxmag", type=float, default=19.5)
    a = ap.parse_args(); os.makedirs(OUT, exist_ok=True); os.makedirs("docs/img", exist_ok=True)
    C, Cc, Sc, valid0 = fields(a.cell, 5, a.maxmag); rng = np.random.default_rng(0); res = []; panels = {}
    for kind, sm, erode in (("density", 1.0, 10), ("reddening", 1.5, 10)):
        D, v0 = make_D(kind, C, Cc, Sc, valid0, sm)
        obs, skel, rd = web_stats(D, v0, erode); panels[kind] = (D, v0, skel)
        print(f"\n[{kind}] cells of {a.cell:.0f}\": valid area {obs['valid_px']} px | skeleton {obs['skel_px']} px | comps>=25: {obs['comps_ge']} | "
              f"longest {obs['longest']} px | junctions/1000 px {obs['junc_per_1000_skel']:.1f} | orientation chi2 {obs['orient_chi2']:.0f} (8 dof) | frac<30° of plane {obs['frac_near_plane']:.2f}")
        for ctrl in ("random_phase", "smooth_poisson"):
            S = []
            for _ in range(a.nsur):
                if ctrl == "random_phase": Ds = surrogate(D, v0, rng)
                elif kind == "density":
                    lam = np.maximum(norm_blur(C, valid0, 15), 0); Ds, _ = make_D(kind, rng.poisson(lam).astype(float), Cc, Sc, valid0, sm)
                else:
                    lam = np.maximum(norm_blur(Cc, valid0, 15), 0); cm = norm_blur(Sc / np.maximum(Cc, 1), valid0 & (Cc > 0), 15)
                    Cs = rng.poisson(lam).astype(float); Ds, _ = make_D(kind, C, Cs, Cs * cm + rng.normal(0, 0.15, Cs.shape) * np.sqrt(Cs), valid0, sm)
                S.append(web_stats(Ds, v0, erode)[0])
            S = pd.DataFrame(S)
            for k in ("skel_per_1000_valid", "comps_ge", "longest", "junc_per_1000_skel", "orient_chi2", "frac_near_plane"):
                z = (obs[k] - S[k].mean()) / max(S[k].std(), 1e-9)
                res.append(dict(field=kind, control=ctrl, metric=k, obs=round(obs[k], 3), null_mean=round(S[k].mean(), 3), null_sd=round(S[k].std(), 3), z=round(z, 1)))
    r = pd.DataFrame(res); r.to_csv(f"{OUT}/dust_roman_vs_controls.csv", index=False); print("\n", r.to_string(index=False))
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(12, 6))
    for A_, (k, (D, v0, skel)) in zip(ax, panels.items()):
        A_.imshow(np.where(v0, D, np.nan), origin="lower", cmap="gray_r"); ys, xs = np.where(skel); A_.scatter(xs, ys, s=1.5, c="cyan"); A_.set_title(f"{k}: filaments (cyan)"); A_.axis("off")
    fig.tight_layout(); fig.savefig("docs/img/dust_web_roman.png", dpi=90)


if __name__ == "__main__":
    main()
