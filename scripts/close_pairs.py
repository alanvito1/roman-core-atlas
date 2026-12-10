"""Very close pairs (<2.5") in the multiband catalog: real wide binary or detector artifact?

Sample: point sources, flags 0, AB_F158 < --maglim (multiband catalog v1).
 A. Counterpart in other filters vs. distance to the nearest neighbor (nn_distance). A real source is detected in the other
    filters (F129 PSF is smaller than or equal to the F158 one); a spurious/split source in F158 disappears. Main test.
 B. Landy-Szalay xi(theta) against a smoothed-density null (two smoothing scales): a population of binaries
    would appear as a break/rise at ~1" above the clustering trend; a smooth xi is just clustering below the null scale.
 C. Color: P(|z|<2) that both members have the same F129-F184 / F158-F213 color (split star: ~1; real pairs: ~0).
Usage: python scripts/close_pairs.py [--maglim 19]. Output: tables on stdout and outputs/close_pairs/*.csv
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter

NN_BINS = [0, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 1.5, 2.5, 5]
XI_EDGES = np.array([0.3, 0.4, 0.5, 0.7, 1.0, 1.5, 2.5, 4, 6, 10, 15, 25])


CAT = "outputs/catalog/gc_multiband_v1.parquet"; OUT = "outputs/close_pairs"


def load(maglim, need_bands=False):
    d = pd.read_parquet(CAT)
    d = d[(d.warning_flags == 0) & (~d.is_extended) & (d.ab_f158 < maglim)]
    if need_bands:
        d = d[d.ab_f129.notna() & d.ab_f184.notna()]
    d = d.reset_index(drop=True); ra0, de0 = d.ra.median(), d.dec.median()
    d["x"] = (d.ra - ra0) * np.cos(np.radians(de0)) * 3600; d["y"] = (d.dec - de0) * 3600
    return d


def xi_ls(P, edges, rng, nrand=5, bs=3.0, sig=10):
    n = len(P); xe = np.arange(P[:, 0].min(), P[:, 0].max() + bs, bs); ye = np.arange(P[:, 1].min(), P[:, 1].max() + bs, bs)
    H, _, _ = np.histogram2d(P[:, 0], P[:, 1], [xe, ye]); S = gaussian_filter(H, sig) * (gaussian_filter((H > 0).astype(float), sig) > .5)
    ii, jj = np.unravel_index(rng.choice(S.size, size=nrand * n, p=(S / S.sum()).ravel()), S.shape)
    R = np.c_[xe[ii] + rng.uniform(0, bs, nrand * n), ye[jj] + rng.uniform(0, bs, nrand * n)]
    tD, tR = cKDTree(P), cKDTree(R); m = len(R)
    DD = np.diff(tD.count_neighbors(tD, edges)) / 2; RR = np.diff(tR.count_neighbors(tR, edges)) / 2; DR = np.diff(tD.count_neighbors(tR, edges))
    xi = (DD / (n * (n - 1) / 2) - 2 * DR / (n * m) + RR / (m * (m - 1) / 2)) / (RR / (m * (m - 1) / 2))
    return xi, DD


def main():
    global CAT, OUT
    ap = argparse.ArgumentParser(); ap.add_argument("--maglim", type=float, default=19.0); ap.add_argument("--cat", default=CAT); ap.add_argument("--out", default=OUT); a = ap.parse_args()
    CAT, OUT = a.cat, a.out; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(1)

    d = load(a.maglim); d["nnb"] = pd.cut(d.nn_distance, NN_BINS); g = d.groupby("nnb", observed=True)
    A = pd.DataFrame({"n": g.size(), **{f"tem_{f}": g[f"ab_{f}"].apply(lambda s: s.notna().mean()) for f in ("f106", "f129", "f184", "f213")},
                      "sep_f129_median_mas": g.sep_f129_mas.median(), "sharpness": g.sharpness.median(), "psf_gof": g.psf_gof.median()}).round(3)
    print(f"A. counterpart in the other filters vs distance to the neighbor (AB_F158<{a.maglim}, n={len(d)})\n{A.to_string()}\n")
    A.to_csv(OUT + "/A_counterpart.csv")

    b = load(a.maglim, need_bands=True); P = b[["x", "y"]].to_numpy()
    print(f"B. xi(theta), sample with F129+F184 (n={len(b)}); the null smooths at 30\" and 15\"")
    rows = {}
    for sig in (10, 5):
        xi, DD = xi_ls(P, XI_EDGES, rng, sig=sig); rows[f"xi_smooth{sig*3}"] = xi; rows["pairs"] = DD
    B = pd.DataFrame(rows, index=[f"{l}-{h}" for l, h in zip(XI_EDGES[:-1], XI_EDGES[1:])]).round(3); print(B.to_string() + "\n"); B.to_csv(OUT + "/B_xi.csv")

    t = cKDTree(P); pr = t.query_pairs(XI_EDGES[-1], output_type="ndarray"); s = np.hypot(*(P[pr[:, 0]] - P[pr[:, 1]]).T)
    if len(pr) > 3_000_000: pr = pr[rng.choice(len(pr), 3_000_000, replace=False)]  # memory: C uses a subsample of pairs
    s = np.hypot(*(P[pr[:, 0]] - P[pr[:, 1]]).T)
    u, v = b.iloc[pr[:, 0]].reset_index(drop=True), b.iloc[pr[:, 1]].reset_index(drop=True)
    z1 = ((u.ab_f129 - u.ab_f184) - (v.ab_f129 - v.ab_f184)) / np.hypot(np.hypot(u.aberr_f129, u.aberr_f184), np.hypot(v.aberr_f129, v.aberr_f184))
    z2 = ((u.ab_f158 - u.ab_f213) - (v.ab_f158 - v.ab_f213)) / np.hypot(np.hypot(u.aberr_f158, u.aberr_f213), np.hypot(v.aberr_f158, v.aberr_f213))
    C = pd.DataFrame({"sep": pd.cut(s, XI_EDGES), "same_color_F129_F184": (np.abs(z1) < 2).to_numpy(), "same_color_F158_F213": (np.abs(z2) < 2).to_numpy()}).groupby("sep", observed=True).agg(["mean", "size"])
    C = C.iloc[:, [0, 1, 2]].round(3); C.columns = ["P(same color 1)", "pairs", "P(same color 2)"]
    print("C. fraction of pairs whose two members have the same color (|z|<2)\n" + C.to_string()); C.to_csv(OUT + "/C_color.csv")


if __name__ == "__main__":
    main()
