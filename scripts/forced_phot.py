"""Forced photometry (empirical PSF, joint linear fit) on Roman L2 *_cal.asdf exposures (F146, program 1054).

Method (no WCS/gwcs/roman_datamodels; uses scripts/asdf_mini.py):
 1. For each exposure, fit a polynomial (ra,dec)->(x,y) from the exposure's own L2 catalog (x_psf,y_psf <-> ra_psf,dec_psf).
 2. Master list = union of the catalogs by on-sky coincidence (0.25"), positions from the first catalog.
 3. One ePSF per exposure (photutils EPSFBuilder, bright isolated unsaturated stars).
 4. All master sources are fitted TOGETHER (sparse linear least squares, positions refined by Gauss-Newton) -> flux of each
    in DN/s, with deblending of neighbours. Background: smoothed block percentile.
Outputs: outputs/f146/forced/master.parquet and outputs/f146/forced/<exposure>.parquet (flux, flux_err, local chi2).
Uso: python scripts/forced_phot.py [--max N] [--only substr]
"""
import argparse, glob, os, sys, time
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.interpolate import RectBivariateSpline
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsqr
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(__file__))
import asdf_mini as A

ROOT = "data/mast_l2/mastDownload/roman"
OUT = os.environ.get("FP_OUT", "outputs/f146/forced")
H = 6            # fit footprint half-width (px) -> 13x13
OS = 4           # ePSF oversampling


def tangent(ra, dec, ra0, dec0):
    r, d, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    cosc = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    xi = np.cos(d) * np.sin(r - r0) / cosc
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / cosc
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600


def design(u, v, order=3):
    u = u / 1000.0; v = v / 1000.0
    return np.stack([u ** i * v ** j for i in range(order + 1) for j in range(order + 1 - i)], 1)


def fit_poly(u, v, x, y, order=3):
    m = np.ones(len(u), bool)
    for _ in range(4):
        M = design(u[m], v[m], order)
        cx = np.linalg.lstsq(M, x[m], rcond=None)[0]; cy = np.linalg.lstsq(M, y[m], rcond=None)[0]
        Ma = design(u, v, order)
        rx, ry = x - Ma @ cx, y - Ma @ cy
        s = 1.4826 * np.median(np.abs(np.hypot(rx, ry)[m] - np.median(np.hypot(rx, ry)[m]))) + 1e-3
        m = np.hypot(rx, ry) < 4 * s + 0.05
    return cx, cy, float(np.sqrt(np.mean(np.hypot(rx, ry)[m] ** 2))), int(m.sum())


PREFIX = "r0105402"   # field of 29-30 Sep (WFI13 at 266.326,-29.083); 15 Sep is a different field


def exposures():
    out = []
    for d in sorted(glob.glob(f"{ROOT}/{PREFIX}*_f146")):
        cal = glob.glob(d + "/*_cal.asdf"); cat = glob.glob(d + "/*_cat.parquet")
        if cal and cat and os.path.getsize(cal[0]) > 1e8:
            out.append((os.path.basename(d), cal[0], cat[0]))
    return out


def read_cat(path):
    c = pd.read_parquet(path, columns=["x_psf", "y_psf", "ra_psf", "dec_psf", "psf_flux", "kron_abmag", "sharpness"])
    return c[np.isfinite(c.x_psf) & np.isfinite(c.ra_psf)].reset_index(drop=True)


def build_master(exps):
    ra0 = dec0 = None
    master = None
    trans = {}
    for name, cal, cat in exps:
        c = read_cat(cat)
        if ra0 is None:
            ra0, dec0 = c.ra_psf.median(), c.dec_psf.median()
        u, v = tangent(c.ra_psf.values, c.dec_psf.values, ra0, dec0)
        b = (c.psf_flux > np.nanpercentile(c.psf_flux, 50)) & (c.psf_flux < np.nanpercentile(c.psf_flux, 97))
        cx, cy, rms, n = fit_poly(u[b], v[b], c.x_psf.values[b], c.y_psf.values[b])
        trans[name] = (cx, cy)
        print(f"  {name}: {len(c)} sources, sky->pix fit rms={rms:.3f}px (n={n})", flush=True)
        if master is None:
            master = pd.DataFrame({"u": u, "v": v, "ra": c.ra_psf.values, "dec": c.dec_psf.values})
            continue
        tr = cKDTree(np.c_[master.u, master.v])
        dist, _ = tr.query(np.c_[u, v])
        new = dist > 0.25
        master = pd.concat([master, pd.DataFrame({"u": u[new], "v": v[new], "ra": c.ra_psf.values[new], "dec": c.dec_psf.values[new]})],
                           ignore_index=True)
    master["id"] = np.arange(len(master))
    return master, trans, (ra0, dec0)


def background(D, bad, blk=64):
    n = D.shape[0] // blk
    X = np.where(bad, np.nan, D)[: n * blk, : n * blk].reshape(n, blk, n, blk)
    with np.errstate(all="ignore"):
        q = np.nanpercentile(X.transpose(0, 2, 1, 3).reshape(n, n, -1), 30, axis=2)
    q = np.where(np.isfinite(q), q, np.nanmedian(q))
    z = ndi.zoom(q, blk, order=1, mode="nearest")
    out = np.full(D.shape, np.nanmedian(q), np.float32)
    out[: z.shape[0], : z.shape[1]] = z
    return ndi.uniform_filter(out, 33)


def build_epsf(D, bad, xs, ys, flux):
    from astropy.nddata import NDData
    from astropy.table import Table
    from photutils.psf import EPSFBuilder, extract_stars
    tr = cKDTree(np.c_[xs, ys])
    nn = tr.query(np.c_[xs, ys], k=2)[0][:, 1]
    lo, hi = np.nanpercentile(flux, [70, 90])
    ok = (flux > lo) & (flux < hi) & (nn > 12) & (xs > 20) & (xs < D.shape[1] - 20) & (ys > 20) & (ys < D.shape[0] - 20)
    idx = np.where(ok)[0]
    # avoid stars with bad/saturated pixels in the footprint
    keep = []
    for i in idx:
        x0, y0 = int(round(xs[i])), int(round(ys[i]))
        if not bad[y0 - 3:y0 + 4, x0 - 3:x0 + 4].any() and bad[y0 - 12:y0 + 13, x0 - 12:x0 + 13].mean() < 0.06:
            keep.append(i)
    keep = np.array(keep, int)[:400]
    print(f"    ePSF candidates: {ok.sum()} ; without bad pixels: {len(keep)}", flush=True)
    if len(keep) < 20:
        raise RuntimeError("too few stars for the ePSF")
    tab = Table({"x": xs[keep], "y": ys[keep]})
    stars = extract_stars(NDData(D, mask=bad), tab, size=25)
    bld = EPSFBuilder(oversampling=OS, maxiters=6, progress_bar=False)
    epsf, fitted = bld(stars)
    return epsf, len(keep)


def make_psf_eval(epsf):
    data = np.asarray(epsf.data, float)
    ny, nx = data.shape
    cy, cx = (ny - 1) / 2.0, (nx - 1) / 2.0
    sp = RectBivariateSpline(np.arange(ny), np.arange(nx), data, kx=3, ky=3)
    # normalise: sum over the 13x13 footprint of a centred star = 1
    g = np.arange(-H, H + 1)
    GX, GY = np.meshgrid(g, g)
    s = sp.ev(cy + GY * OS, cx + GX * OS).sum()

    def ev(dx, dy, der=0):
        """der=0 value; der=1 d/ddx ; der=2 d/ddy (per pixel)."""
        if der == 0:
            return sp.ev(cy + dy * OS, cx + dx * OS) / s
        if der == 1:
            return sp.ev(cy + dy * OS, cx + dx * OS, dx=0, dy=1) * OS / s   # first spline argument = y axis
        return sp.ev(cy + dy * OS, cx + dx * OS, dx=1, dy=0) * OS / s
    return ev


def forced(D, E, bad, xs, ys, ev, iters=3, free_pos=True, maxshift=0.35):
    """Joint linear fit (flux) + Gauss-Newton refinement of the positions (columns dP/dx, dP/dy).
    free_pos=False -> fixed positions (strict forced photometry)."""
    ny, nx = D.shape
    n = len(xs)
    xs = xs.copy(); ys = ys.copy()
    g = np.arange(-H, H + 1)
    ox, oy = np.meshgrid(g, g)
    ox, oy = ox.ravel(), oy.ravel()
    for it in range(iters if free_pos else 1):
        xc = np.round(xs).astype(int); yc = np.round(ys).astype(int)
        px = xc[:, None] + ox[None, :]; py = yc[:, None] + oy[None, :]
        inside = (px >= 0) & (px < nx) & (py >= 0) & (py < ny)
        pxc = np.clip(px, 0, nx - 1); pyc = np.clip(py, 0, ny - 1)
        good = inside & ~bad[pyc, pxc] & (E[pyc, pxc] > 0)
        ddx, ddy = px - xs[:, None], py - ys[:, None]
        val = ev(ddx, ddy)
        w = np.where(good, 1.0 / np.where(good, E[pyc, pxc], 1), 0.0)
        rows = (pyc * nx + pxc)
        sel = good & (np.abs(val) > 1e-6)
        uniq, inv = np.unique(rows[sel], return_inverse=True)
        ar = np.arange(n)[:, None]
        cols = [np.broadcast_to(ar, rows.shape)[sel]]
        vals = [(val * w)[sel]]
        rr = [inv]
        ncol = n
        if free_pos:
            for k, der in enumerate((1, 2), start=1):
                dv = ev(ddx, ddy, der)
                cols.append(np.broadcast_to(ar, rows.shape)[sel] + k * n); vals.append((dv * w)[sel]); rr.append(inv)
            ncol = 3 * n
        A_ = coo_matrix((np.concatenate(vals), (np.concatenate(rr), np.concatenate(cols))), shape=(len(uniq), ncol)).tocsr()
        d = D.ravel()[uniq] / E.ravel()[uniq]
        sol = lsqr(A_, d, atol=1e-7, btol=1e-7, iter_lim=400)[0]
        f = sol[:n]
        if free_pos and it < iters - 1:
            a, b = sol[n:2 * n], sol[2 * n:]
            ok = f > 0
            dxs = np.where(ok, -a / np.where(ok, f, 1), 0); dys = np.where(ok, -b / np.where(ok, f, 1), 0)
            xs += np.clip(dxs, -maxshift, maxshift); ys += np.clip(dys, -maxshift, maxshift)
    diag = np.asarray(A_[:, :n].multiply(A_[:, :n]).sum(0)).ravel()
    ferr = 1 / np.sqrt(np.maximum(diag, 1e-12))
    res = d - A_ @ sol
    Ab = (A_[:, :n] != 0).astype(float)
    npx = np.asarray(Ab.sum(0)).ravel()
    chi = (Ab.T @ (res ** 2)) / np.maximum(npx, 1)
    return f, ferr, chi, npx, xs, ys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=0)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    exps = [e for e in exposures() if a.only in e[0]]
    if a.max:
        exps = exps[: a.max]
    print(len(exps), "exposures", flush=True)
    mp = f"{OUT}/master.parquet"
    allx = exposures()
    if os.path.exists(mp):
        master = pd.read_parquet(mp)
        info = np.load(f"{OUT}/master_info.npy", allow_pickle=True).item()
        ra0, dec0 = info["ra0"], info["dec0"]
        trans = info["trans"]
        missing = [e for e in exps if e[0] not in trans]
    else:
        missing = exps
    if not os.path.exists(mp) or missing:
        print("building master list...", flush=True)
        master, trans, (ra0, dec0) = build_master(allx)
        master.to_parquet(mp)
        np.save(f"{OUT}/master_info.npy", {"ra0": ra0, "dec0": dec0, "trans": trans}, allow_pickle=True)
        print("master:", len(master), "sources", flush=True)
    for name, cal, cat in exps:
        outp = f"{OUT}/{name}.parquet"
        if os.path.exists(outp):
            continue
        t0 = time.time()
        tree, get, _ = A.load(cal)
        r = tree["roman"]
        D = get(r["data"]).astype("f4"); E = get(r["err"]).astype("f4"); Q = get(r["dq"])
        bad = ((Q & ~np.uint32(4)) != 0) | ~np.isfinite(D) | ~np.isfinite(E)
        D = np.where(bad, 0, D)
        bkg = background(D, bad)
        Dm = (D - bkg).astype("f4")
        cx, cy = trans[name]
        M = design(master.u.values, master.v.values)
        xs, ys = M @ cx, M @ cy
        inb = (xs > 3) & (xs < D.shape[1] - 4) & (ys > 3) & (ys < D.shape[0] - 4)
        c = read_cat(cat)
        # catalog reference flux, only used to choose ePSF stars
        tr = cKDTree(np.c_[c.x_psf, c.y_psf])
        dd, jj = tr.query(np.c_[xs, ys])
        fref = np.where(dd < 1.0, c.psf_flux.values[np.minimum(jj, len(c) - 1)], np.nan)
        epsf, nst = build_epsf(Dm, bad, xs[inb], ys[inb], fref[inb])
        ev = make_psf_eval(epsf)
        ii = np.where(inb)[0]
        f, fe, chi, npx, xr, yr = forced(Dm, E, bad, xs[ii], ys[ii], ev)
        out = pd.DataFrame({"id": master.id.values[ii], "x": xr, "y": yr, "x0": xs[ii], "y0": ys[ii], "flux": f, "flux_err": fe, "chi2": chi,
                            "npix": npx, "cat_psf_flux": fref[ii]})
        out["t"] = r["meta"]["exposure"]["start_time"]
        out.to_parquet(outp)
        print(f"{name}: {len(out)} sources, ePSF from {nst} stars, {time.time() - t0:.0f}s, "
              f"med S/N(f>0)={np.nanmedian(out.flux / out.flux_err):.1f}", flush=True)


if __name__ == "__main__":
    main()
