"""Find small compact groups ("clumps") of sources and score how regular / symmetric their arrangement is against random
arrangements of the same N points in the same disc (Monte Carlo, five scale-free metrics, min-p statistic).

Metrics (lower = more regular): mirror symmetry, k-fold rotational symmetry (k=2..6), collinearity, ring (circle fit), spacing CV.
For each clump: p = P(min over metrics of null p-value <= observed). Then a Bonferroni factor for the number of clumps tested.
Outputs: outputs/clumps/clumps.csv, outputs/clumps/clumps_top.csv, docs/img/clumps_top.png
Usage: python scripts/clump_regularity.py [--mags 17 18.5] [--nmin 6 --nmax 25] [--sims 40]
"""
import argparse, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

ANG = np.deg2rad(np.arange(0, 180, 6))
RNG = np.random.default_rng(11)


def nn_mean(P):
    d = cKDTree(P).query(P, k=2)[0][:, 1]
    return d.mean(), d


def sym_score(P, Q):  # mean distance of transformed points to nearest original, / mean NN spacing
    return cKDTree(P).query(Q)[0].mean()


def metrics(P):
    P = P - P.mean(0); mu, d = nn_mean(P)
    # mirror
    best = 9
    for t in ANG:
        c, s = np.cos(2 * t), np.sin(2 * t); R = np.array([[c, s], [s, -c]])
        best = min(best, sym_score(P, P @ R.T))
    mirror = best / mu
    rot = 9
    for k in range(2, 7):
        a = 2 * np.pi / k; R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
        rot = min(rot, sym_score(P, P @ R.T))
    rot /= mu
    ev = np.linalg.eigvalsh(np.cov(P.T)); line = np.sqrt(max(ev[0], 0) / ev[1])
    A = np.c_[2 * P, np.ones(len(P))]; b = (P ** 2).sum(1)
    sol = np.linalg.lstsq(A, b, rcond=None)[0]; cc = sol[:2]; rr = np.sqrt(max(sol[2] + cc @ cc, 1e-12))
    ring = np.std(np.hypot(*(P - cc).T)) / rr
    cv = d.std() / d.mean()
    return np.array([mirror, rot, line, ring, cv])


NAMES = ["mirror symmetry", "rotational symmetry", "collinear", "ring", "even spacing"]


def null_draw(n, R):
    r = R * np.sqrt(RNG.random(n)); t = 2 * np.pi * RNG.random(n)
    return np.c_[r * np.cos(t), r * np.sin(t)]


def find_clumps(P, link, nmin, nmax):
    pairs = cKDTree(P).query_pairs(link, output_type="ndarray")
    if len(pairs) == 0: return []
    g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(P),) * 2)
    nc, lab = connected_components(g, directed=False); sz = np.bincount(lab)
    return [np.where(lab == k)[0] for k in range(nc) if nmin <= sz[k] <= nmax]


NB = [(6, 8), (9, 12), (13, 25)]
def nbin(n): return next(i for i, (lo, hi) in enumerate(NB) if lo <= n <= hi)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mags", type=float, nargs="+", default=[17.0, 18.5])
    ap.add_argument("--nmin", type=int, default=6); ap.add_argument("--nmax", type=int, default=25)
    ap.add_argument("--sims", type=int, default=40, help="Poisson realisations per tile for the selection-matched null")
    ap.add_argument("--tile", type=float, default=90.0)
    a = ap.parse_args()
    cat = pd.read_parquet("outputs/catalog/release/gc_roman_v1.parquet").reset_index(drop=True)
    cat["x"] = -(cat.ra - 266.41683) * np.cos(np.deg2rad(-29.0078)) * 3600; cat["y"] = (cat.dec + 29.00781) * 3600
    rows = []
    for mag in a.mags:
        sub = cat[(cat.ab_f158 <= mag) & (cat.quality == 0)].reset_index(drop=True)
        P = sub[["x", "y"]].values
        ti, tj = np.floor(P[:, 0] / a.tile).astype(int), np.floor(P[:, 1] / a.tile).astype(int)
        real, null = [], [[] for _ in NB]
        for (i, j) in sorted(set(zip(ti, tj))):
            m = (ti == i) & (tj == j); n = m.sum()
            if n < 30: continue
            Q = P[m]; link = 0.5 * a.tile / np.sqrt(n)
            for idx in find_clumps(Q, link, a.nmin, a.nmax):
                real.append((sub.index[m][idx], Q[idx]))
            for _ in range(a.sims):                      # same N, same tile, same link, homogeneous Poisson
                U = RNG.random((n, 2)) * a.tile
                for idx in find_clumps(U, link, a.nmin, a.nmax):
                    null[nbin(len(idx))].append(metrics(U[idx]))
        null = [np.array(v) for v in null]
        print(f"F158<={mag}: {len(P)} sources; real clumps {len(real)}; null clumps per N-bin {[len(v) for v in null]}", flush=True)
        for ids, Q in real:
            nb = nbin(len(Q)); nl = null[nb]
            obs = metrics(Q); p = (nl <= obs).mean(0) if len(nl) else np.ones(5)
            rank = nl.argsort(0).argsort(0) / len(nl); pmin = p.min()
            pc = (rank.min(1) <= pmin).mean()
            c = Q.mean(0); R = np.hypot(*(Q - c).T).max()
            rows.append(dict(mag_limit=mag, n=len(Q), ra=cat.loc[sub.loc[ids, "id"].index, "ra"].mean() if False else sub.loc[ids, "ra"].mean(), dec=sub.loc[ids, "dec"].mean(), x=c[0], y=c[1], radius_arcsec=R,
                             best_pattern=NAMES[int(np.argmin(p))], p_best_metric=pmin, p_clump=pc,
                             **{f"p_{n_.split()[0]}": v for n_, v in zip(NAMES, p)}, ids=";".join(sub.loc[ids, "id"])))
    R = pd.DataFrame(rows)
    R["p_bonf"] = np.minimum(1, R.p_clump * len(R))
    R = R.sort_values("p_clump").reset_index(drop=True); R.insert(0, "rank", np.arange(1, len(R) + 1))
    R.to_csv("outputs/clumps/clumps.csv", index=False)
    print(f"clumps tested: {len(R)}; p_clump<0.05: {(R.p_clump<0.05).sum()} (expected ~{0.05*len(R):.1f}); <0.01: {(R.p_clump<0.01).sum()} (expected ~{0.01*len(R):.1f}); Bonferroni<0.05: {(R.p_bonf<0.05).sum()}")
    print(R.head(12)[["rank", "mag_limit", "n", "ra", "dec", "best_pattern", "p_clump", "p_bonf"]].round(4).to_string(index=False))
    R.head(30).to_csv("outputs/clumps/clumps_top.csv", index=False)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, axs = plt.subplots(3, 6, figsize=(14, 7.2))
    for ax, (_, r) in zip(axs.ravel(), R.head(18).iterrows()):
        Q = cat[cat.id.isin(r.ids.split(";"))][["x", "y"]].values - [r.x, r.y]
        ax.scatter(Q[:, 0], Q[:, 1], s=40, c="C1"); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"#{int(r['rank'])} N={int(r.n)} {r.best_pattern} p={r.p_clump:.3f}", fontsize=7)
        ax.set_xlim(-r.radius_arcsec * 1.3, r.radius_arcsec * 1.3); ax.set_ylim(-r.radius_arcsec * 1.3, r.radius_arcsec * 1.3)
    fig.suptitle("Most regular compact groups (vs the same selection applied to random fields)"); fig.tight_layout(); fig.savefig("docs/img/clumps_top.png", dpi=105)


if __name__ == "__main__":
    main()
