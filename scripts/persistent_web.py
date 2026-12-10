"""Persistent homology of the "web" (dust/stellar density) in the Galactic Center patch, against Gaussian surrogates.

Fields (grid aligned to the patch, largest rectangle without holes):
  dens: log of the smoothed point-source density (cell --dcell, sigma --dsig cells).
  ext:  median F158-F213 color per --ecell arcsec cell (stars AB<19.5, error<0.1): reddening proxy.
Cubical filtration (gudhi) by sublevel of f and of -f: H0 = components, H1 = loops/holes of the structure.
Null: surrogates with the SAME power spectrum and the SAME histogram (amplitude adjusted), random phases -> the test
measures topology beyond what spectrum+histogram explain (filaments, connected loops). Same test as Rossi et al. (arXiv 2604.09148) in another regime.
Output: table on stdout and outputs/persistent_web/*.csv|png. Usage: python scripts/persistent_web.py [--nsur 300]
"""
import argparse, os
import numpy as np, pandas as pd
import gudhi
from scipy.ndimage import gaussian_filter, median_filter
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt


CAT = "outputs/catalog/gc_multiband_v1.parquet"; OUT = "outputs/persistent_web"


def load():
    d = pd.read_parquet(CAT)
    d = d[(d.warning_flags == 0) & (~d.is_extended)].reset_index(drop=True)
    d["x"] = (d.ra - d.ra.median()) * np.cos(np.radians(d.dec.median())) * 3600; d["y"] = (d.dec - d.dec.median()) * 3600
    best = (1e18, 0)
    for th in range(0, 90):  # angle that minimizes the bounding box (aligns to the patch)
        c, s = np.cos(np.radians(th)), np.sin(np.radians(th)); u = d.x * c + d.y * s; v = -d.x * s + d.y * c
        best = min(best, (np.ptp(u) * np.ptp(v), th))
    c, s = np.cos(np.radians(best[1])), np.sin(np.radians(best[1])); d["u"] = d.x * c + d.y * s; d["v"] = -d.x * s + d.y * c
    return d, best[1]


def rect_of(mask):
    h, w = mask.shape; hist = np.zeros(w, int); best = (0,)
    for i in range(h):
        hist = np.where(mask[i], hist + 1, 0); st = []
        for j in range(w + 1):
            cur = hist[j] if j < w else 0
            while st and hist[st[-1]] >= cur:
                hh = hist[st.pop()]; l = st[-1] + 1 if st else 0
                if hh * (j - l) > best[0]: best = (hh * (j - l), i - hh + 1, i + 1, l, j)
            st.append(j)
    return best[1:]  # i0,i1,j0,j1


def fields(d, a, rot):
    u, v = d.u.to_numpy(), d.v.to_numpy(); cc = 12.0
    ue = np.arange(u.min(), u.max() + cc, cc); ve = np.arange(v.min(), v.max() + cc, cc)
    H, _, _ = np.histogram2d(u, v, [ue, ve]); i0, i1, j0, j1 = rect_of(median_filter((H > 0).astype(int), 3) > 0)
    ur = (ue[i0], ue[i1]); vr = (ve[j0], ve[j1])
    print(f"rectangle {ur[1]-ur[0]:.0f}\" x {vr[1]-vr[0]:.0f}\" (aligned, rotation {rot} deg)")
    inb = d.u.between(*ur) & d.v.between(*vr)
    # density
    nu, nv = int((ur[1] - ur[0]) / a.dcell), int((vr[1] - vr[0]) / a.dcell)
    Hd, _, _ = np.histogram2d(u[inb], v[inb], [nu, nv], [ur, vr]); dens = np.log(gaussian_filter(Hd, a.dsig) + 0.5)
    # extinction (median color per cell, filled by normalized convolution)
    g = d[inb & (d.ab_f158 < 19.5) & d.ab_f213.notna() & (d.aberr_f158 < .1) & (d.aberr_f213 < .1)]
    nu2, nv2 = int((ur[1] - ur[0]) / a.ecell), int((vr[1] - vr[0]) / a.ecell)
    iu = np.clip(((g.u - ur[0]) / a.ecell).astype(int), 0, nu2 - 1); iv = np.clip(((g.v - vr[0]) / a.ecell).astype(int), 0, nv2 - 1)
    col = (g.ab_f158 - g.ab_f213).to_numpy(); M = np.full((nu2, nv2), np.nan)
    df = pd.DataFrame({"i": iu.to_numpy(), "j": iv.to_numpy(), "c": col}).groupby(["i", "j"]).c.agg(["median", "size"])
    df = df[df["size"] >= a.minstars]; M[df.index.get_level_values(0), df.index.get_level_values(1)] = df["median"].to_numpy()
    ok = np.isfinite(M); w = gaussian_filter(ok.astype(float), 1.0); ext = gaussian_filter(np.where(ok, M, 0), 1.0) / np.maximum(w, 1e-3)
    ext = np.where(w > 0.05, ext, np.nanmedian(M)); print(f"dens {dens.shape}, ext {ext.shape} ({ok.mean()*100:.0f}% of cells with measured color)")
    return dens, ext


def detrend(f, deg):
    x, y = np.meshgrid(np.linspace(-1, 1, f.shape[0]), np.linspace(-1, 1, f.shape[1]), indexing="ij")
    A = np.stack([x.ravel() ** i * y.ravel() ** j for i in range(deg + 1) for j in range(deg + 1 - i)], 1)
    return f - (A @ np.linalg.lstsq(A, f.ravel(), rcond=None)[0]).reshape(f.shape)


def pers(f):
    cc = gudhi.CubicalComplex(top_dimensional_cells=f); cc.compute_persistence()
    out = {}
    for dim in (0, 1):
        p = np.asarray(cc.persistence_intervals_in_dimension(dim)).reshape(-1, 2)
        p = p[np.isfinite(p[:, 1])]; out[dim] = p[:, 1] - p[:, 0]
    return out


def summarize(f, thr):
    r = {}
    for sgn, name in ((1, "low"), (-1, "high")):  # sublevel of f (low regions) and of -f (high regions)
        p = pers(sgn * f)
        for dim in (0, 1):
            for t in thr: r[f"H{dim}_{name}_N(pers>{t:g}s)"] = int((p[dim] > t).sum())
            r[f"H{dim}_{name}_total/s"] = float(p[dim].sum())
    return r


def surrogate(f, rng, taper=0.1):
    """AAFT: gaussianize f by ranks, randomize the phases keeping the spectrum of the gaussianized field, and map back to the histogram of f."""
    from scipy.signal.windows import tukey
    from scipy.stats import norm
    n = f.size; r = np.empty(n); r[np.argsort(f.ravel())] = np.arange(n); z = norm.ppf((r + 0.5) / n).reshape(f.shape)
    w = np.outer(tukey(f.shape[0], taper * 2), tukey(f.shape[1], taper * 2)); amp = np.abs(np.fft.rfft2(z * w))
    ph = np.angle(np.fft.rfft2(rng.standard_normal(f.shape))); s = np.fft.irfft2(amp * np.exp(1j * ph), s=f.shape)
    out = np.empty(n); out[np.argsort(s.ravel())] = np.sort(f.ravel()); return out.reshape(f.shape)


def main():
    global CAT, OUT
    ap = argparse.ArgumentParser(); ap.add_argument("--cat", default=CAT); ap.add_argument("--out", default=OUT); ap.add_argument("--nsur", type=int, default=300); ap.add_argument("--dcell", type=float, default=6.0); ap.add_argument("--dsig", type=float, default=1.5)
    ap.add_argument("--ecell", type=float, default=12.0); ap.add_argument("--minstars", type=int, default=6)
    ap.add_argument("--detrend", type=int, default=0, help="degree of the 2D polynomial subtracted beforehand (0 = none)"); a = ap.parse_args()
    CAT, OUT = a.cat, a.out; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(7)
    d, rot = load(); dens, ext = fields(d, a, rot); res = {}
    for name, f in (("density", dens), ("reddening", ext)):
        if a.detrend: f = detrend(f, a.detrend)
        s = f.std(); f = (f - f.mean()) / s; thr = (0.25, 0.5, 1.0)
        obs = summarize(f, thr); sur = pd.DataFrame([summarize(surrogate(f, rng), thr) for _ in range(a.nsur)])
        t = pd.DataFrame({"obs": pd.Series(obs), "sur_mean": sur.mean(), "sur_sd": sur.std()}); t["z"] = (t.obs - t.sur_mean) / t.sur_sd.replace(0, np.nan)
        t["p_emp"] = [(np.mean(np.abs(sur[k] - sur[k].mean()) >= abs(obs[k] - sur[k].mean()))) for k in t.index]
        t.round(3).to_csv(f"{OUT}/{name}{'_detrend'+str(a.detrend) if a.detrend else ''}.csv"); res[name] = t
        print(f"\n== {name} (grid {f.shape}, {a.nsur} surrogates)\n{t.round(3).to_string()}")
        fig, ax = plt.subplots(1, 2, figsize=(10, 4.5)); ax[0].imshow(f.T, origin="lower", cmap="magma"); ax[0].set_title(name)
        po = pers(-f)[1]; ps = np.concatenate([pers(-surrogate(f, rng))[1] for _ in range(20)])
        ax[1].hist(ps, bins=np.linspace(0, 2, 30), weights=np.full(ps.size, 1 / 20), alpha=.5, label="surrogates (mean)"); ax[1].hist(po, bins=np.linspace(0, 2, 30), histtype="step", lw=2, label="observado")
        ax[1].set_yscale("log"); ax[1].set_xlabel("H1 persistence (in standard deviations)  [high regions]"); ax[1].legend(); plt.tight_layout(); plt.savefig(f"{OUT}/{name}.png", dpi=110); plt.close()


if __name__ == "__main__":
    main()
