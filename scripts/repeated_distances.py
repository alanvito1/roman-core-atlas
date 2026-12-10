"""Repeated distances / regular structure in the MAST L4 catalog (F158): artifact detector, in the spirit of Erdos's problem
(random points do not repeat distances or directions; excess repetition = geometric structure, not physical).

 1. Pixel phase: the fractional part of x,y (centroid, windowed centroid, PSF) must be uniform; Rayleigh harmonics k=1,2 (N R^2 ~ Exp(1)).
 2. Repeated distances: fine histogram (0.05 px) of pair separations; peaks above a smooth background (robust z via MAD).
 3. Anisotropy: (a) harmonics of the angle of 0.5-4" pairs in the pixel frame; (b) halo/spikes around very
    bright stars: companions >3 mag fainter, radial and angular excess vs. control stars (same count of faint neighbors).
Usage: python scripts/repeated_distances.py. Output: stdout and outputs/repeated_distances/*.csv
"""
import glob, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.ndimage import median_filter

COLS = ["x_centroid", "y_centroid", "x_centroid_win", "y_centroid_win", "x_psf", "y_psf", "ra", "dec", "kron_abmag", "warning_flags", "is_extended"]


def load():
    out = []
    for f in sorted(glob.glob("data/mast/mastDownload/roman/*_f158/*_cat.parquet")):
        c = pd.read_parquet(f, columns=COLS)
        if len(c) < 5000: continue
        c = c[(c.warning_flags == 0) & (~c.is_extended)].reset_index(drop=True); c["sky"] = f.replace("\\", "/").split("_")[-3][-6:]
        out.append(c)
    return out


def phase_test(sc):
    rows = []
    for col in ("x_centroid", "y_centroid", "x_centroid_win", "y_centroid_win", "x_psf", "y_psf"):
        for sel, name in ((np.ones(len(sc), bool), "all"), (sc.kron_abmag.to_numpy() < 19, "AB<19")):
            q = sc[col].to_numpy()[sel]; fr = q - np.floor(q); n = len(q)
            r = {f"NR2_k{k}": n * np.abs(np.mean(np.exp(2j * np.pi * k * fr))) ** 2 for k in (1, 2)}
            h, _ = np.histogram(fr, 20, (0, 1)); chi2 = ((h - n / 20) ** 2 / (n / 20)).sum()
            rows.append(dict(column=col, sample=name, n=n, **r, p_k1=np.exp(-r["NR2_k1"]), p_k2=np.exp(-r["NR2_k2"]), chi2_19dof=chi2,
                             max_dev_pct=100 * np.abs(h / (n / 20) - 1).max()))
    return pd.DataFrame(rows)


def spikes(sc, rmax=60.0, w=0.05):
    P = sc[["x_psf", "y_psf"]].to_numpy(); pr = cKDTree(P).query_pairs(rmax, output_type="ndarray"); s = np.hypot(*(P[pr[:, 0]] - P[pr[:, 1]]).T)
    edges = np.arange(0.3, rmax + w, w); h, _ = np.histogram(s, edges); base = median_filter(h.astype(float), 81, mode="nearest")
    z = (h - base) / np.sqrt(np.maximum(base, 1)); mad = 1.4826 * np.median(np.abs(z - np.median(z)))
    zr = (z - np.median(z)) / mad; c = 0.5 * (edges[1:] + edges[:-1]); top = np.argsort(-np.abs(zr))[:5]
    return dict(n_pairs=len(pr), overdisp=mad, max_z=float(np.abs(zr).max()), n_gt5=int((np.abs(zr) > 5).sum()), top=[(round(float(c[i]), 2), round(float(zr[i]), 1)) for i in top])


def pair_angles(sc, pix):
    P = sc[["x_psf", "y_psf"]].to_numpy(); pr = cKDTree(P).query_pairs(4.0 / pix, output_type="ndarray"); dv = P[pr[:, 1]] - P[pr[:, 0]]
    s = np.hypot(*dv.T) * pix; k = s >= 0.5; th = np.arctan2(dv[k, 1], dv[k, 0]); n = len(th)
    return {f"m{m}": float(n * np.abs(np.mean(np.exp(1j * m * th))) ** 2) for m in (2, 4, 6, 8, 12)}, n  # ~Exp(1) under isotropy


def halo(sc, pix, bright=16.5, ctrl=(17.5, 18.5), dm=3.0, rin=0.8, rout=5.0, rbase=(8.0, 14.0)):
    P = sc[["x_psf", "y_psf"]].to_numpy(); m = sc.kron_abmag.to_numpy(); t = cKDTree(P); res = {}
    for name, sel in (("bright", m < bright), ("control", (m > ctrl[0]) & (m < ctrl[1]))):
        idx = np.where(sel)[0]; rad, ang = [], []
        for i, nb in zip(idx, t.query_ball_point(P[idx], rbase[1] / pix)):
            nb = np.array([j for j in nb if j != i and m[j] > m[i] + dm], int)
            if len(nb) == 0: continue
            d = P[nb] - P[i]; rad.append(np.hypot(*d.T) * pix); ang.append(np.arctan2(d[:, 1], d[:, 0]))
        rad = np.concatenate(rad) if rad else np.array([]); ang = np.concatenate(ang) if ang else np.array([])
        area = lambda a, b: np.pi * (b ** 2 - a ** 2); base = ((rad >= rbase[0]) & (rad < rbase[1])).sum() / area(*rbase) / len(idx)
        edges = [0.8, 1.2, 1.8, 2.5, 3.5, 5.0]; prof = [((rad >= a) & (rad < b)).sum() / area(a, b) / len(idx) / max(base, 1e-12) for a, b in zip(edges[:-1], edges[1:])]
        sel2 = (rad >= rin) & (rad < rout); a2 = ang[sel2]; n2 = len(a2)
        hm = {f"m{k}": float(n2 * np.abs(np.mean(np.exp(1j * k * a2))) ** 2) if n2 else np.nan for k in (1, 2, 4, 6, 8, 12)}
        h, _ = np.histogram(a2, 36, (-np.pi, np.pi)); chi2 = ((h - n2 / 36) ** 2 / (n2 / 36)).sum() if n2 else np.nan
        res[name] = dict(centers=len(idx), total_length=int(sel2.sum()), radial_excess=[round(float(x), 2) for x in prof], chi2_35dof=chi2, harm=hm)
    return res


def main():
    os.makedirs("outputs/repeated_distances", exist_ok=True); allph = []
    for sc in load():
        name = sc.sky[0]; dx = np.polyfit(sc.x_psf, sc.ra, 1)[0] * np.cos(np.radians(sc.dec.mean())) * 3600; pix = abs(dx)
        print(f"\n######## skycell {name}: {len(sc)} sources, scale {pix:.4f} \"/px")
        ph = phase_test(sc); ph.insert(0, "skycell", name); allph.append(ph)
        print("-- 1. pixel phase (NR2 ~ Exp(1) if uniform; small p = structure)\n" + ph.drop(columns="skycell").round(4).to_string(index=False))
        sp = spikes(sc); print(f"-- 2. repeated distances: {sp['n_pairs']} pairs, overdispersion (MAD) {sp['overdisp']:.2f}, |z|>5: {sp['n_gt5']}, max |z| {sp['max_z']:.1f}, peaks (px, z): {sp['top']}")
        an, n = pair_angles(sc, pix); print(f"-- 3a. pair-angle harmonics 0.5-4\" (n={n}; ~1 if isotropic): {({k: round(v, 2) for k, v in an.items()})}")
        for k, v in halo(sc, pix).items():
            print(f"-- 3b. halo [{k}] centers={v['centers']} companions(0.8-5\")={v['total_length']} radial excess vs 8-14\" in (0.8-1.2/1.2-1.8/1.8-2.5/2.5-3.5/3.5-5\"): {v['radial_excess']} | angular chi2(35 dof)={v['chi2_35dof']:.0f} | harm {({a: round(b, 1) for a, b in v['harm'].items()})}")
    pd.concat(allph).to_csv("outputs/repeated_distances/phase.csv", index=False)


if __name__ == "__main__":
    main()
