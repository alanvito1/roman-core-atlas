"""'Out of the box' experiment: eigenvalue statistics (Riemann/GUE/Ginibre) and Benford's law applied to the Galactic Center.

Tongue-in-cheek hypotheses, with serious controls (they can and probably will come out null):
 E1. Complex spacing ratio (Sa-Ribeiro-Prosen 2020; independent of local density, no "unfolding"): for each star, z=(p_NN-p)/(p_NNN-p)
     with positions as complex numbers. <|z|> and <cos(theta)> distinguish Poisson (~2/3, 0), repulsive Ginibre-like points (eigenvalues of a random
     complex matrix; the 2D analogue of the GUE of the zeta zeros) and clustered ones. Reference values SIMULATED here. Null: Poisson with the same smoothed
     density + hard detector exclusion (--rex), drawn many times. Samples by brightness (the exclusion matters less for the bright ones).
 E2. Benford's law in the fluxes (10^(-0.4 AB)) by filter and brightness range: Nigrini MAD and chi2. For a power law dN/dF ~ F^-(1+a) the first-digit
     distribution is P(d) = (d^-a - (d+1)^-a)/(1-10^-a). Exact Benford is the limit a->0 (flux uniform in log); complete star counts
     have a~0.9 (d1~0.53). Conformity with Benford in a real catalog only shows up if incompleteness flattens the counts: artifact, not law.
Usage: python scripts/out_of_the_box.py [--cat outputs/catalog/gc_multiband_v2.parquet]. Output: stdout and outputs/out_of_the_box/*.csv
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter
from scipy.optimize import minimize_scalar


def ratio_stats(P, margin=None, box=None):
    t = cKDTree(P); d, j = t.query(P, k=3); a = P[j[:, 1]] - P; b = P[j[:, 2]] - P
    z = (a[:, 0] + 1j * a[:, 1]) / (b[:, 0] + 1j * b[:, 1]); r = np.abs(z); c = np.cos(np.angle(z))
    if box is not None:  # discard stars near the edge (truncated neighbors)
        k = (P[:, 0] > box[0] + margin) & (P[:, 0] < box[1] - margin) & (P[:, 1] > box[2] + margin) & (P[:, 1] < box[3] - margin)
        r, c = r[k], c[k]
    return r.mean(), c.mean(), len(r)


def reference_values(rng):
    n = 3000; out = {}
    G = (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))) / np.sqrt(2); ev = np.linalg.eigvals(G) / np.sqrt(n)
    ev = ev[np.abs(ev) < 0.8]; P = np.c_[ev.real, ev.imag]; out["Ginibre (autovalores, matriz complexa)"] = ratio_stats(P)[:2]
    Q = rng.uniform(0, 1, (60000, 2)); out["Poisson 2D"] = ratio_stats(Q, 0.02, (0, 1, 0, 1))[:2]
    return out


def null_points(P, n, rng, rex, bs=3.0, sig=10, over=1.6):
    xe = np.arange(P[:, 0].min(), P[:, 0].max() + bs, bs); ye = np.arange(P[:, 1].min(), P[:, 1].max() + bs, bs)
    H, _, _ = np.histogram2d(P[:, 0], P[:, 1], [xe, ye]); S = gaussian_filter(H, sig, mode="nearest") + 1e-9  # full rectangular patch: no mask
    m = int(over * n) if rex > 0 else n
    ii, jj = np.unravel_index(rng.choice(S.size, size=m, p=(S / S.sum()).ravel()), S.shape)
    R = np.c_[xe[ii] + rng.uniform(0, bs, m), ye[jj] + rng.uniform(0, bs, m)]
    if rex > 0:  # hard exclusion: remove one of each pair closer than rex (random order), then subsample to n
        pr = cKDTree(R).query_pairs(rex, output_type="ndarray"); drop = set(); order = rng.permutation(len(pr))
        for k in order:
            a, b = pr[k]
            if a not in drop and b not in drop: drop.add(b)
        keep = np.setdiff1d(np.arange(m), np.fromiter(drop, int)); R = R[rng.choice(keep, size=min(n, len(keep)), replace=False)]
    return R


def e1(d, rng, nnull, rex):
    P = d[["x", "y"]].to_numpy(); box = (P[:, 0].min(), P[:, 0].max(), P[:, 1].min(), P[:, 1].max()); rows = []
    for lim in (16.5, 17.5, 18.5, 19.5, 21.0):
        s = P[d.ab_f158.to_numpy() < lim]; n = len(s)
        if n < 500: continue
        dens = n / ((box[1] - box[0]) * (box[3] - box[2])); marg = 3.0 / np.sqrt(dens)
        ro, co, nk = ratio_stats(s, marg, box); res = {"sample": f"AB<{lim}", "n": n, "NN_med_arcsec": float(np.median(cKDTree(s).query(s, k=2)[0][:, 1])), "r_obs": ro, "cos_obs": co}
        for name, rx in (("Poisson", 0.0), (f"Poisson+exclusion {rex}\"", rex)):
            v = np.array([ratio_stats(null_points(s, n, rng, rx), marg, box)[:2] for _ in range(nnull)])
            res[f"r_{name}"] = v[:, 0].mean(); res[f"z_r_{name}"] = (ro - v[:, 0].mean()) / v[:, 0].std(); res[f"z_cos_{name}"] = (co - v[:, 1].mean()) / v[:, 1].std()
        rows.append(res)
    return pd.DataFrame(rows)


def benford_table(d):
    rows = []; exp = np.log10(1 + 1 / np.arange(1, 10))
    for f in ("f062", "f087", "f106", "f129", "f158", "f184", "f213"):
        ab = d[f"ab_{f}"].dropna().to_numpy(); fl = 10 ** (-0.4 * (ab - 25.0))  # arbitrary unit (AB=25 -> 1)
        for name, sel in (("all", np.ones(len(fl), bool)), ("AB<19 (nearly complete)", ab < 19.0), ("AB>19 (incomplete)", ab >= 19.0)):
            x = fl[sel]
            if len(x) < 300: continue
            dig = (x / 10 ** np.floor(np.log10(x))).astype(int).clip(1, 9); p = np.bincount(dig, minlength=10)[1:] / len(x)
            mad = np.mean(np.abs(p - exp)); chi2 = len(x) * np.sum((p - exp) ** 2 / exp)
            a_fit = minimize_scalar(lambda a: np.sum((p - (np.arange(1, 10) ** -a - (np.arange(1, 10) + 1) ** -a) / (1 - 10 ** -a)) ** 2), bounds=(0.05, 3), method="bounded").x
            rows.append(dict(filter=f, sample=name, n=len(x), MAD=mad, chi2_8dof=chi2, d1=p[0], d9=p[8], alpha_digits=a_fit))
    return pd.DataFrame(rows)


def slope_direct(d):  # slope of the cumulative flux count: N(>F) ~ F^-alpha, fit over the AB 15-18 range (complete), F158
    ab = d.ab_f158.to_numpy(); lo, hi = 15.0, 18.0; s = ab[(ab > lo) & (ab < hi)]
    # truncated MLE: p(AB) ~ 10^(beta*AB), beta = 0.4*alpha
    from scipy.optimize import minimize_scalar as ms
    ll = lambda b: -(np.sum(b * np.log(10) * s) - len(s) * np.log((10 ** (b * hi) - 10 ** (b * lo)) / (b * np.log(10)))) if abs(b) > 1e-6 else 1e9
    b = ms(ll, bounds=(0.05, 1.2), method="bounded").x; return b / 0.4


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cat", default="outputs/catalog/gc_multiband_v2.parquet"); ap.add_argument("--nnull", type=int, default=100)
    ap.add_argument("--rex", type=float, default=0.45); ap.add_argument("--skip-e1", action="store_true"); a = ap.parse_args(); rng = np.random.default_rng(5)
    os.makedirs("outputs/out_of_the_box", exist_ok=True)
    d = pd.read_parquet(a.cat); d = d[(d.warning_flags == 0) & (~d.is_extended)].reset_index(drop=True)
    d["x"] = (d.ra - d.ra.median()) * np.cos(np.radians(d.dec.median())) * 3600; d["y"] = (d.dec - d.dec.median()) * 3600
    pd.set_option("display.width", 250)
    if not a.skip_e1:
        print("== E1. complex spacing ratio (simulated reference values: <r>, <cos>)")
        for k, v in reference_values(rng).items(): print(f"   {k}: <r>={v[0]:.4f} <cos>={v[1]:+.4f}")
        t = e1(d, rng, a.nnull, a.rex); print(t.round(4).to_string(index=False)); t.to_csv("outputs/out_of_the_box/E1_spacing_ratio.csv", index=False)
    print("\n== E2. Benford's law in the fluxes (expected d1=0.301, d9=0.046; MAD<0.006 = conforming, >0.015 = non-conforming [Nigrini])")
    b = benford_table(d); print(b.round(4).to_string(index=False)); b.to_csv("outputs/out_of_the_box/E2_benford.csv", index=False)
    al = slope_direct(d); d1 = lambda a_: (1 - 2 ** -a_) / (1 - 10 ** -a_)
    print(f"\ndirect count slope (AB 15-18, F158): alpha = {al:.2f}; expected d1 for a complete power law = {d1(al):.3f} (exact Benford = 0.301, alpha=0)")


if __name__ == "__main__":
    main()
