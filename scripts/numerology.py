"""Numerology battery on the Galactic Center catalog, with multiple-comparison control.

PRE-REGISTRATION (constants and quantities fixed BEFORE seeing any result):
  A. d2/d1 ratio (2nd/1st neighbor, d1>=0.5")      : phi, sqrt2, sqrt3, 2, sqrt5, e, pi, 3, 3/2
  B. pair separation in arcsec (0.5-10")           : phi, sqrt2, sqrt3, 2, sqrt5, e, pi, 2pi, 3, 5
  C. colors F129-F184 and F158-F213 (0-5 mag)      : 1/phi, phi, sqrt2, sqrt3, 2, sqrt5, e, 3, pi, 4  (x2 colors)
  D. AB magnitude F158 (12-24)                     : 10phi, 10sqrt2, 10sqrt3, 5pi, 5e, 7pi, 8e, 13.8
  F. angle (degrees) of the vector to the nearest neighbor: golden angle 137.508 and 222.492, 36, 72, 108, 144, 60, 360/7
  G. prime pixel columns (integer x_psf, y_psf): mean count in prime columns vs random subsets of odd columns
  H. count per 10" cell in Fibonacci numbers (1,2,3,5,8,13,21,34,55): mean z vs random sets of counts
Peak test (A-D,F): fine histogram (bin 0.01; 1 degree in F), baseline = running median (21 bins), z=(obs-base)/sqrt(base);
p = rank of |z| of the special value among the |z| of the 120 neighboring bins (LOCAL empirical null, calibrated by the catalog's own structure).
Control: the same battery on --nnull null catalogs (Poisson positions with the smoothed density + 0.45" exclusion, shuffled magnitudes/colors)
-> distribution of "how many tests give p<0.05" and of the smallest p. Usage: python scripts/numerology.py [--nnull 50]
"""
import argparse, glob, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.ndimage import median_filter
from out_of_the_box import null_points

PHI = (1 + 5 ** .5) / 2; E = np.e; PI = np.pi
SPEC = {
    "A ratio d2/d1": ((1.0, 4.0), .01, {"phi": PHI, "sqrt2": 2 ** .5, "sqrt3": 3 ** .5, "2": 2, "sqrt5": 5 ** .5, "e": E, "pi": PI, "3": 3, "3/2": 1.5}),
    "B separation (arcsec)": ((0.5, 10.0), .01, {"phi": PHI, "sqrt2": 2 ** .5, "sqrt3": 3 ** .5, "2": 2, "sqrt5": 5 ** .5, "e": E, "pi": PI, "2pi": 2 * PI, "3": 3, "5": 5}),
    "C1 color F129-F184": ((0.0, 5.0), .01, {"1/phi": 1 / PHI, "phi": PHI, "sqrt2": 2 ** .5, "sqrt3": 3 ** .5, "2": 2, "sqrt5": 5 ** .5, "e": E, "3": 3, "pi": PI, "4": 4}),
    "C2 color F158-F213": ((0.0, 5.0), .01, {"1/phi": 1 / PHI, "phi": PHI, "sqrt2": 2 ** .5, "sqrt3": 3 ** .5, "2": 2, "sqrt5": 5 ** .5, "e": E, "3": 3, "pi": PI, "4": 4}),
    "D AB F158": ((12.0, 24.0), .01, {"10phi": 10 * PHI, "10sqrt2": 10 * 2 ** .5, "10sqrt3": 10 * 3 ** .5, "5pi": 5 * PI, "5e": 5 * E, "7pi": 7 * PI, "8e": 8 * E, "13.8": 13.8}),
    "F NN angle (deg)": ((0.0, 360.0), 1.0, {"137.508 (golden)": 137.508, "222,492": 222.492, "36": 36, "72": 72, "108": 108, "144": 144, "60": 60, "360/7": 360 / 7}),
}


def spike_p(h, idx, win=21, loc=60):
    b = median_filter(h.astype(float), win, mode="nearest"); z = (h - b) / np.sqrt(np.maximum(b, 1.0))
    lo, hi = max(0, idx - loc), min(len(h), idx + loc + 1); nb = np.delete(z[lo:hi], idx - lo)
    return (1 + np.sum(np.abs(nb) >= abs(z[idx]))) / (len(nb) + 1), z[idx]


def quantities(P, ab, c1, c2):
    t = cKDTree(P); dd, jj = t.query(P, k=3); k = dd[:, 1] >= 0.5
    q = {"A ratio d2/d1": dd[k, 2] / dd[k, 1]}
    pr = t.query_pairs(10.0, output_type="ndarray"); s = np.hypot(*(P[pr[:, 0]] - P[pr[:, 1]]).T); q["B separation (arcsec)"] = s[s >= 0.5]
    q["C1 color F129-F184"] = c1[np.isfinite(c1)]; q["C2 color F158-F213"] = c2[np.isfinite(c2)]; q["D AB F158"] = ab
    v = P[jj[:, 1]] - P; q["F NN angle (deg)"] = np.degrees(np.arctan2(v[:, 1], v[:, 0])) % 360
    return q


def battery(P, ab, c1, c2):
    out = []
    for name, x in quantities(P, ab, c1, c2).items():
        (lo, hi), w, consts = SPEC[name]; edges = np.arange(lo, hi + w / 2, w); h, _ = np.histogram(x, edges)
        for cn, v in consts.items():
            idx = int((v - lo) // w)
            if 0 <= idx < len(h): p, z = spike_p(h, idx); out.append((name, cn, p, z))
    return out


def prime_test(rng, nperm=5000):
    cx, cy = {}, {}
    for f in sorted(glob.glob("data/mast/mastDownload/roman/*_f158/*_cat.parquet")):
        c = pd.read_parquet(f, columns=["x_psf", "y_psf", "warning_flags", "is_extended"]);
        if len(c) < 5000: continue
        c = c[(c.warning_flags == 0) & (~c.is_extended)]
        for col, dct in (("x_psf", cx), ("y_psf", cy)):
            for k, v in zip(*np.unique(np.floor(c[col].dropna()).astype(int), return_counts=True)): dct[k] = dct.get(k, 0) + v
    res = []
    for name, dct in (("x_psf", cx), ("y_psf", cy)):
        n = np.zeros(max(dct) + 1);
        for k, v in dct.items(): n[k] = v
        cols = np.arange(3, len(n)); cols = cols[(cols % 2 == 1) & (n[cols] > 0)]
        sieve = np.ones(len(n), bool); sieve[:2] = False
        for i in range(2, int(len(n) ** .5) + 1):
            if sieve[i]: sieve[i * i::i] = False
        pr = np.where(sieve)[0]; pr = pr[(pr % 2 == 1) & np.isin(pr, cols)]
        obs = n[pr].mean(); null = np.array([n[rng.choice(cols, len(pr), replace=False)].mean() for _ in range(nperm)])
        res.append(("G prime columns", name, (1 + np.sum(np.abs(null - null.mean()) >= abs(obs - null.mean()))) / (nperm + 1), (obs - null.mean()) / null.std()))
    return res


def fib_test(P, rng, nperm=5000):
    H, _, _ = np.histogram2d(P[:, 0], P[:, 1], [np.arange(P[:, 0].min(), P[:, 0].max(), 10.0), np.arange(P[:, 1].min(), P[:, 1].max(), 10.0)])
    c = H.ravel().astype(int); h = np.bincount(c); b = median_filter(h.astype(float), 7, mode="nearest"); z = (h - b) / np.sqrt(np.maximum(b, 1))
    fib = [1, 2, 3, 5, 8, 13, 21, 34, 55]; fib = [f for f in fib if f < len(h)]; pool = np.arange(1, min(len(h), 70))
    obs = z[fib].mean(); null = np.array([z[rng.choice(pool, len(fib), replace=False)].mean() for _ in range(nperm)])
    return [("H 10\" cells in Fibonacci", "mean z", (1 + np.sum(np.abs(null - null.mean()) >= abs(obs - null.mean()))) / (nperm + 1), (obs - null.mean()) / null.std())]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cat", default="outputs/catalog/gc_multiband_v2.parquet"); ap.add_argument("--nnull", type=int, default=50)
    a = ap.parse_args(); rng = np.random.default_rng(2026); os.makedirs("outputs/numerology", exist_ok=True)
    d = pd.read_parquet(a.cat); d = d[(d.warning_flags == 0) & (~d.is_extended)].reset_index(drop=True)
    P = np.c_[(d.ra - d.ra.median()) * np.cos(np.radians(d.dec.median())) * 3600, (d.dec - d.dec.median()) * 3600]
    ab = d.ab_f158.to_numpy(); c1 = (d.ab_f129 - d.ab_f184).to_numpy(); c2 = (d.ab_f158 - d.ab_f213).to_numpy()
    rows = battery(P, ab, c1, c2) + prime_test(rng) + fib_test(P, rng)
    T = pd.DataFrame(rows, columns=["quantity", "constant", "p", "z"]); T["bonf_p"] = (T.p * len(T)).clip(upper=1)
    T.to_csv("outputs/numerology/tests.csv", index=False); pd.set_option("display.width", 200)
    N = len(T); print(f"{N} pre-registered tests. p<0.05: {(T.p < .05).sum()} (expected by chance ~{0.05*N:.1f}); p<0.01: {(T.p < .01).sum()}; smallest p = {T.p.min():.4f} (Bonferroni threshold {0.05/N:.4f})")
    print(T.sort_values("p").head(10).round(4).to_string(index=False))
    nb = len(battery(P, ab, c1, c2)); cnt, mn = [], []
    for i in range(a.nnull):
        Pn = null_points(P, len(P), rng, 0.45); perm = rng.permutation(len(P)); r = battery(Pn, ab[perm], c1[perm], c2[perm]); ps = np.array([x[2] for x in r])
        cnt.append((ps < .05).sum()); mn.append(ps.min())
    cnt, mn = np.array(cnt), np.array(mn); ps = T.p.to_numpy()[:nb]; real_cnt = (ps < .05).sum()
    print(f"\ncontrol: {a.nnull} null catalogs, {nb} peak tests each. p<0.05 per catalog: mean {cnt.mean():.1f} +- {cnt.std():.1f} (min {cnt.min()}, max {cnt.max()}); real: {real_cnt} "
          f"(empirical p of the count = {(1+np.sum(cnt >= real_cnt))/(a.nnull+1):.2f})")
    print(f"smallest p per null catalog: median {np.median(mn):.4f}; real: {ps.min():.4f} (global p = fraction of nulls with smallest p <= real = {(1+np.sum(mn <= ps.min()))/(a.nnull+1):.2f})")
    pd.DataFrame({"n_p05": cnt, "min_p": mn}).to_csv("outputs/numerology/nulls.csv", index=False)


if __name__ == "__main__":
    import sys; sys.path.insert(0, os.path.dirname(__file__)); main()
