"""Deep-learning point-source detector for the crowded Roman L2 images, compared with a classical baseline.

Training labels: sources of the forced-photometry master list with S/N>5 in one exposure (left part of the detector),
plus synthetic stars injected with the empirical ePSF. Test: the *held-out right strip* of the same exposure, where
known stars are injected (log-uniform S/N) and recovered by
  (a) the CNN (small U-Net, CPU),
  (b) a matched-filter detector (optimal linear baseline), (c) photutils DAOStarFinder.
The comparison is recall of the injected stars at the *same number of unmatched detections*.

Usage: python scripts/dl_detector.py [--steps 1500] [--exp 0]
Outputs: outputs/dl/model.pt, outputs/dl/results.json, docs/img/dl_detector.png
"""
import argparse, json, os, sys, time
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(__file__))
import asdf_mini as A
import forced_phot as FP
import torch, torch.nn as nn, torch.nn.functional as F

torch.set_num_threads(max(1, os.cpu_count() - 2))
RNG = np.random.default_rng(7)
XTEST = 3300          # columns >= XTEST are held out
T = 64


def local_scatter(Dm, bad, blk=32):
    n = Dm.shape[0] // blk
    X = np.where(bad, np.nan, Dm)[: n * blk, : n * blk].reshape(n, blk, n, blk).transpose(0, 2, 1, 3).reshape(n, n, -1)
    with np.errstate(all="ignore"):
        med = np.nanmedian(X, axis=2, keepdims=True)
        mad = 1.4826 * np.nanmedian(np.abs(X - med), axis=2)
    mad = np.where(np.isfinite(mad), mad, np.nanmedian(mad))
    z = ndi.zoom(mad, blk, order=1, mode="nearest")
    out = np.full(Dm.shape, np.median(mad), "f4"); out[: z.shape[0], : z.shape[1]] = z
    return out


def load_exposure(k):
    name, cal, cat = FP.exposures()[k]
    tree, get, _ = A.load(cal)
    r = tree["roman"]
    D = get(r["data"]).astype("f4"); E = get(r["err"]).astype("f4"); Q = get(r["dq"])
    bad = ((Q & ~np.uint32(4)) != 0) | ~np.isfinite(D) | ~np.isfinite(E)
    D = np.where(bad, 0, D)
    Dm = (D - FP.background(D, bad)).astype("f4")
    E = np.where(bad | (E <= 0), np.nan, E)
    E = np.where(np.isfinite(E), E, np.nanmedian(E)).astype("f4")
    # The pipeline error image ignores confusion noise (the pixel scatter is ~14x larger in the crowded field), so every
    # S/N below is defined against the *local robust pixel scatter* (32x32 block MAD of the background-subtracted image).
    E = np.maximum(E, local_scatter(Dm, bad))
    f = pd.read_parquet(f"{FP.OUT}/{name}.parquet")
    f = f[(f.flux / f.flux_err > 5) & np.isfinite(f.flux)]
    return name, Dm, E, bad, f


def psf_stamp(ev, dx=0.0, dy=0.0, h=FP.H):
    g = np.arange(-h, h + 1)
    GX, GY = np.meshgrid(g, g)
    return ev(GX - dx, GY - dy, 0).astype("f4")


def inject(img, xs, ys, fl, ev):
    h = FP.H
    for x, y, f in zip(xs, ys, fl):
        xi, yi = int(round(x)), int(round(y))
        if xi < h or yi < h or xi >= img.shape[1] - h or yi >= img.shape[0] - h:
            continue
        img[yi - h:yi + h + 1, xi - h:xi + h + 1] += f * psf_stamp(ev, x - xi, y - yi)


def to_input(Dm, E, bad):
    Z = np.where(bad, 0, Dm / E)
    return np.stack([np.arcsinh(Z / 3.0), bad.astype("f4")]).astype("f4")


class UNet(nn.Module):
    def __init__(s, c=24):
        super().__init__()
        def blk(i, o): return nn.Sequential(nn.Conv2d(i, o, 3, padding=1), nn.BatchNorm2d(o), nn.ReLU(), nn.Conv2d(o, o, 3, padding=1), nn.BatchNorm2d(o), nn.ReLU())
        s.e1, s.e2, s.e3 = blk(2, c), blk(c, 2 * c), blk(2 * c, 4 * c)
        s.u2, s.d2 = nn.ConvTranspose2d(4 * c, 2 * c, 2, 2), blk(4 * c, 2 * c)
        s.u1, s.d1 = nn.ConvTranspose2d(2 * c, c, 2, 2), blk(2 * c, c)
        s.out = nn.Conv2d(c, 1, 1)

    def forward(s, x):
        a = s.e1(x); b = s.e2(F.max_pool2d(a, 2)); m = s.e3(F.max_pool2d(b, 2))
        b = s.d2(torch.cat([s.u2(m), b], 1)); a = s.d1(torch.cat([s.u1(b), a], 1))
        return s.out(a)[:, 0]


def heat(shape, xs, ys, sig=1.0):
    H = np.zeros(shape, "f4")
    for x, y in zip(xs, ys):
        xi, yi = int(round(x)), int(round(y))
        for yy in range(max(0, yi - 3), min(shape[0], yi + 4)):
            for xx in range(max(0, xi - 3), min(shape[1], xi + 4)):
                H[yy, xx] = max(H[yy, xx], np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * sig ** 2)))
    return H


def sn_to_flux(sn, Eloc, s2):   # flux giving matched-filter S/N = sn
    return sn * Eloc / np.sqrt(s2)


def make_batch(Dm, E, bad, tree, pos, ev, s2, bs):
    X, Y = [], []
    for _ in range(bs):
        while True:
            x0 = RNG.integers(20, XTEST - T - 20); y0 = RNG.integers(20, Dm.shape[0] - T - 20)
            if bad[y0:y0 + T, x0:x0 + T].mean() < 0.2: break
        tile = Dm[y0:y0 + T, x0:x0 + T].copy()
        e = E[y0:y0 + T, x0:x0 + T]
        ids = tree.query_ball_point([x0 + T / 2, y0 + T / 2], T * 0.75)
        px = [(pos[i, 0] - x0, pos[i, 1] - y0) for i in ids if 0 <= pos[i, 0] - x0 < T and 0 <= pos[i, 1] - y0 < T]
        n = RNG.integers(0, 20)
        ix = RNG.uniform(7, T - 7, n); iy = RNG.uniform(7, T - 7, n)
        sn = np.exp(RNG.uniform(np.log(3.0), np.log(60.0), n))
        fl = sn_to_flux(sn, e[iy.astype(int), ix.astype(int)], s2)
        inject(tile, ix, iy, fl, ev)
        pts = px + [(a, b) for a, b, s in zip(ix, iy, sn) if s >= 5]
        if RNG.random() < 0.5: tile, e, bb = tile[:, ::-1], e[:, ::-1], bad[y0:y0 + T, x0:x0 + T][:, ::-1]; pts = [(T - 1 - a, b) for a, b in pts]
        else: bb = bad[y0:y0 + T, x0:x0 + T]
        X.append(to_input(np.ascontiguousarray(tile), np.ascontiguousarray(e), np.ascontiguousarray(bb)))
        Y.append(heat((T, T), [p[0] for p in pts], [p[1] for p in pts]))
    return torch.from_numpy(np.stack(X)), torch.from_numpy(np.stack(Y))


def predict(model, Dm, E, bad, chunk=512, pad=16):
    model.eval(); out = np.zeros(Dm.shape, "f4"); X = to_input(Dm, E, bad)
    with torch.no_grad():
        for y in range(0, Dm.shape[0], chunk):
            ya, yb = max(0, y - pad), min(Dm.shape[0], y + chunk + pad)
            xa = torch.from_numpy(X[:, ya:yb])[None]
            hh, ww = xa.shape[2:]
            xa = F.pad(xa, (0, (-ww) % 4, 0, (-hh) % 4), mode="reflect")
            p = torch.sigmoid(model(xa))[0, :hh, :ww].numpy()
            out[y:y + chunk] = p[y - ya:y - ya + chunk]
    return out


def peaks(M, thr, size=3):
    mx = ndi.maximum_filter(M, size=size)
    yy, xx = np.where((M == mx) & (M > thr))
    return np.c_[xx, yy].astype(float), M[yy, xx]


def score(det, sc, truth_inj, truth_real, rad=1.5):
    """Return (#unmatched detections, recall flags of injected)."""
    if len(det) == 0: return 0, np.zeros(len(truth_inj), bool)
    td = cKDTree(det)
    d, _ = td.query(truth_inj); rec = d < rad
    allt = np.vstack([truth_inj, truth_real]); dd, _ = cKDTree(allt).query(det)
    return int((dd >= rad).sum()), rec


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--steps", type=int, default=1500); ap.add_argument("--exp", type=int, default=0)
    ap.add_argument("--ninj", type=int, default=4000)
    a = ap.parse_args()
    os.makedirs("outputs/dl", exist_ok=True)
    t0 = time.time()
    name, Dm, E, bad, f = load_exposure(a.exp)
    print(name, "pseudo-truth sources S/N>5:", len(f), flush=True)
    pos = np.c_[f.x.values, f.y.values]
    tree = cKDTree(pos[pos[:, 0] < XTEST + 30])
    pos_tr = pos[pos[:, 0] < XTEST + 30]
    # ePSF from the training region only (avoid leakage of the test strip into the PSF)
    xs0, ys0 = f.x.values, f.y.values; sel = xs0 < XTEST - 30
    epsf, ns = FP.build_epsf(Dm, bad, xs0[sel], ys0[sel], f.cat_psf_flux.values[sel] if np.isfinite(f.cat_psf_flux.values[sel]).any() else f.flux.values[sel])
    ev = FP.make_psf_eval(epsf)
    s2 = float((psf_stamp(ev) ** 2).sum()); print("sum P^2 =", round(s2, 4), "ePSF stars:", ns, flush=True)

    model = UNet(); opt = torch.optim.AdamW(model.parameters(), 2e-3, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, 3e-3, total_steps=a.steps)
    for it in range(a.steps):
        model.train()
        X, Y = make_batch(Dm, E, bad, tree, pos_tr, ev, s2, 32)
        lo = model(X)
        w = 1 + 12 * Y
        loss = (F.binary_cross_entropy_with_logits(lo, Y, reduction="none") * w).mean()
        opt.zero_grad(); loss.backward(); opt.step(); sched.step()
        if it % 100 == 0: print(f"step {it} loss {loss.item():.4f}  {time.time() - t0:.0f}s", flush=True)
    torch.save(model.state_dict(), "outputs/dl/model.pt")

    # ---- held-out test: strip x >= XTEST, inject known stars
    x0 = XTEST
    Dt, Et, bt = Dm[:, x0:].copy(), E[:, x0:], bad[:, x0:]
    realt = pos[pos[:, 0] >= x0] - [x0, 0]
    # injected positions: separated by >= 10 px from each other, away from edges/bad
    cand = []
    while len(cand) < a.ninj:
        x = RNG.uniform(10, Dt.shape[1] - 10); y = RNG.uniform(10, Dt.shape[0] - 10)
        if bt[int(y) - 3:int(y) + 4, int(x) - 3:int(x) + 4].any(): continue
        cand.append((x, y))
    cand = np.array(cand)
    ok = np.ones(len(cand), bool); tr_ = cKDTree(cand)
    for i, j in tr_.query_pairs(10): ok[max(i, j)] = False
    cand = cand[ok]
    sn = np.exp(RNG.uniform(np.log(3.0), np.log(60.0), len(cand)))
    Eloc = Et[cand[:, 1].astype(int), cand[:, 0].astype(int)]
    inject(Dt, cand[:, 0], cand[:, 1], sn_to_flux(sn, Eloc, s2), ev)
    dnear = cKDTree(realt).query(cand)[0] if len(realt) else np.full(len(cand), 99.)
    print(f"test strip {Dt.shape}, injected {len(cand)}, real S/N>5 stars {len(realt)}", flush=True)

    res = {}
    # CNN
    P = predict(model, Dt, Et, bt)
    cnn = {}
    for thr in [0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.15, 0.1, 0.07, 0.05, 0.03]:
        det, sc = peaks(P, thr); fp, rec = score(det, sc, cand, realt); cnn[thr] = (fp, rec)
    # matched filter
    Pst = psf_stamp(ev)[::-1, ::-1]
    MF = fftconvolve(np.where(bt, 0, Dt), Pst, mode="same") / (Et * np.sqrt(s2))
    mf = {}
    for thr in [12, 10, 8, 7, 6, 5.5, 5, 4.5, 4, 3.5, 3.2, 3.0]:
        det, sc = peaks(MF, thr, 5); fp, rec = score(det, sc, cand, realt); mf[thr] = (fp, rec)
    # DAOStarFinder
    from photutils.detection import DAOStarFinder
    dao = {}
    sig = 1.4826 * np.median(abs(Dt - np.median(Dt)))
    for k in [12, 8, 6, 5, 4, 3.5, 3.0, 2.5]:
        t = DAOStarFinder(fwhm=2.0, threshold=k * sig)(Dt)
        det = np.c_[t["xcentroid"], t["ycentroid"]] if t is not None and len(t) else np.zeros((0, 2))
        fp, rec = score(det, None, cand, realt); dao[k] = (fp, rec)

    bins = [(3, 5), (5, 7), (7, 10), (10, 20), (20, 60)]
    def at_fp(curves, target):
        k = min(curves, key=lambda t: abs(curves[t][0] - target)); return k, curves[k]
    ref_thr = 5.0
    target = mf[ref_thr][0]
    print("\nmatched-filter S/N>5 operating point: unmatched detections =", target, flush=True)
    rows = []
    for nme, cv in [("CNN", cnn), ("matched filter", mf), ("DAOStarFinder", dao)]:
        k, (fp, rec) = at_fp(cv, target)
        for lab, msk in [("all", np.ones(len(cand), bool)), ("crowded (nn<4 px)", dnear < 4), ("isolated (nn>8 px)", dnear > 8)]:
            r_ = [float(rec[(sn >= lo) & (sn < hi) & msk].mean()) if ((sn >= lo) & (sn < hi) & msk).sum() > 5 else np.nan for lo, hi in bins]
            rows.append(dict(method=nme, subset=lab, thr=k, unmatched=fp, **{f"{lo}-{hi}": v for (lo, hi), v in zip(bins, r_)}))
    R = pd.DataFrame(rows); print(R.round(3).to_string(), flush=True)
    R.to_csv("outputs/dl/recall_table.csv", index=False)
    json.dump({k: {str(t): int(v[0]) for t, v in cv.items()} for k, cv in dict(cnn=cnn, mf=mf, dao=dao).items()}, open("outputs/dl/results.json", "w"))
    # ---- figure
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    cen = [np.sqrt(lo * hi) for lo, hi in bins]
    for nme, c in [("CNN", "C3"), ("matched filter", "C0"), ("DAOStarFinder", "C2")]:
        sub = R[(R.method == nme) & (R.subset == "all")].iloc[0]
        ax[0].plot(cen, [sub[f"{lo}-{hi}"] for lo, hi in bins], "o-", c=c, label=nme)
        sub = R[(R.method == nme) & (R.subset == "crowded (nn<4 px)")].iloc[0]
        ax[1].plot(cen, [sub[f"{lo}-{hi}"] for lo, hi in bins], "o-", c=c, label=nme)
    for x_, t_ in zip(ax, ["All injected stars", "Crowded: real star within 4 px"]):
        x_.set_xscale("log"); x_.set_xlabel("injected S/N"); x_.set_ylabel("recall"); x_.set_title(t_); x_.grid(alpha=.3); x_.set_ylim(0, 1.02)
    ax[0].legend(title=f"same unmatched detections (~{target})")
    fig.suptitle(f"Held-out strip of {name}: recall of injected stars at equal false-positive count")
    fig.tight_layout(); fig.savefig("docs/img/dl_detector.png", dpi=110)
    print("done", round(time.time() - t0), "s")


if __name__ == "__main__":
    main()
