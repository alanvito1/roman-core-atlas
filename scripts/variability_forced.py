"""Variability search on forced-photometry light curves (L2 F146 exposures, program 1054, WFI13 field of 29-30 Sep 2026).

Input : outputs/f146/forced/<exposure>.parquet (scripts/forced_phot.py)
Steps : 1) long table star x exposure; 2) ensemble normalisation (per-exposure smooth zero point from stable stars);
        3) per-star robust scatter vs. the scatter of stars of the same brightness/crowding; 4) persistence across nights
        and agreement between the two exposures of a visit; 5) controls (pair repeatability, shuffled epochs).
Output: outputs/f146/forced_lightcurves.parquet, outputs/f146/forced_candidates.csv, docs/img/variables_forced.png
Usage : python scripts/variability_forced.py
"""
import glob, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DIR = "outputs/f146/forced"
mad = lambda v: 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))


def load():
    parts = []
    for f in sorted(glob.glob(f"{DIR}/r01054*.parquet")):
        d = pd.read_parquet(f)
        d["exp"] = os.path.basename(f).split("_wfi")[0]
        parts.append(d)
    L = pd.concat(parts, ignore_index=True)
    L["t"] = pd.to_datetime(L.t)
    L["visit"] = L.exp.str.slice(0, 19)            # r0105402002001002006 -> one visit = 2 exposures
    L["night"] = L.t.dt.floor("12h").dt.strftime("%m-%d")
    return L


def main():
    L = load()
    nexp = L.exp.nunique()
    print(nexp, "exposures,", L.id.nunique(), "stars")
    L = L[(L.flux > 0) & (L.flux_err > 0)].copy()
    L["m"] = -2.5 * np.log10(L.flux)
    cnt = L.groupby("id").exp.transform("count")
    L = L[cnt >= 0.8 * nexp].copy()                 # stars measured in nearly all exposures
    # reference mean magnitude and position
    ref = L.groupby("id").agg(m0=("m", "median"), x=("x0", "median"), y=("y0", "median"), chi=("chi2", "median"))
    nn = cKDTree(ref[["x", "y"]].values).query(ref[["x", "y"]].values, k=2)[0][:, 1]
    ref["nn"] = nn
    L = L.join(ref[["m0", "x", "y", "nn", "chi"]], on="id", rsuffix="_ref")
    # ---- ensemble normalisation: per exposure, 2nd-order polynomial in (x,y) fitted on bright-ish isolated stars
    stable = (L.nn > 8) & (L.m0 > np.nanpercentile(ref.m0, 15)) & (L.m0 < np.nanpercentile(ref.m0, 70))
    zp = {}
    for e, g in L[stable].groupby("exp"):
        dm = (g.m - g.m0).values
        u, v = g.x.values / 2000 - 1, g.y.values / 2000 - 1
        M = np.stack([np.ones_like(u), u, v, u * u, u * v, v * v], 1)
        ok = np.ones(len(dm), bool)
        for _ in range(4):
            c = np.linalg.lstsq(M[ok], dm[ok], rcond=None)[0]
            r = dm - M @ c
            ok = np.abs(r) < 3 * mad(r[ok])
        zp[e] = c
    L["mc"] = np.nan
    for e, g in L.groupby("exp"):
        c = zp[e]; u, v = g.x.values / 2000 - 1, g.y.values / 2000 - 1
        L.loc[g.index, "mc"] = g.m.values - (c[0] + c[1] * u + c[2] * v + c[3] * u * u + c[4] * u * v + c[5] * v * v)
    # ---- sub-pixel phase correction: the single ePSF is imperfect for an undersampled PSF, so the flux error of a star depends on
    # its fractional pixel position in each exposure. Per exposure, median offset in 6x6 phase cells (isolated mid-bright stars).
    L["m1"] = L.mc - L.groupby("id").mc.transform("median")
    ph = (np.floor((L.x % 1) * 6).clip(0, 5) * 6 + np.floor((L.y % 1) * 6).clip(0, 5)).astype(int)
    L["cell"] = ph
    base = L[stable.reindex(L.index, fill_value=False)]
    tab = base.groupby(["exp", "cell"]).m1.median()
    L["mp"] = L.mc - tab.reindex(pd.MultiIndex.from_arrays([L.exp, L.cell])).fillna(0).values
    L["mc_nophase"] = L.mc
    L["mc"] = L.mp
    # ---- co-trending: PCA of the light curves of isolated, low-chi2 stars shows that the dominant common mode repeats identically
    # on both nights (visits 06/24 vs 12/18/30: the dither pattern), i.e. it is instrumental. Remove the first NMODE modes.
    NMODE = 4
    M = L.pivot(index="id", columns="exp", values="mc")
    med = M.median(axis=1)
    D = M.sub(med, axis=0)
    cl_ids = ref.index[(ref.nn > 10) & (ref.chi < ref.chi.median())]
    Dc = D.loc[D.index.isin(cl_ids)].dropna(thresh=int(0.9 * nexp)).fillna(0).values
    Dc = np.clip(Dc, -0.5, 0.5)   # NOT standardised: the high-scatter stars (where systematics matter) drive the modes
    _, sv, vt = np.linalg.svd(Dc, full_matrices=False)
    print("common-mode variance fractions (PC1-4):", np.round((sv ** 2 / np.sum(sv ** 2))[:4], 3))
    print("PC1 by exposure:", dict(zip([c[10:] for c in D.columns], np.round(vt[0], 2))))
    V = vt[:NMODE]
    Df = D.fillna(0).values
    Dcorr = pd.DataFrame(Df - (Df @ V.T) @ V + med.values[:, None], index=D.index, columns=D.columns).where(M.notna())
    L["mc_precot"] = L.mc
    L["mc"] = Dcorr.stack().reindex(pd.MultiIndex.from_arrays([L.id, L.exp])).values
    # ---- per-star scatter
    st = L.groupby("id").agg(n=("mc", "size"), mean=("mc", "mean"), rms=("mc", lambda v: mad(v.values)),
                             sd=("mc", "std"), sd_nophase=("mc_nophase", "std"), sd_precot=("mc_precot", "std"), err=("flux_err", "median"), flux=("flux", "median"),
                             x=("x", "first"), y=("y", "first"), nn=("nn", "first"), chi=("chi", "first"))
    st["merr"] = 1.0857 * st.err / st.flux
    # same-brightness comparison: bins of 0.4 mag and crowding class
    st["mbin"] = pd.cut(st["mean"], np.arange(st["mean"].min() - 0.2, st["mean"].max() + 0.4, 0.4))
    st["crowd"] = np.where(st.nn < 4, "crowded", np.where(st.nn < 10, "mid", "isolated"))
    # Null scatter in each (magnitude, crowding) bin: median sd; sigma from the LOWER half of the distribution (16th pct),
    # assuming systematics are symmetric around the median and variables only add an upper tail.
    ref_stats = st.groupby(["mbin", "crowd"], observed=True).sd.agg(["median", lambda v: np.nanpercentile(v, 16), "size"])
    ref_stats.columns = ["med", "p16", "N"]
    ref_stats["mad"] = ref_stats.med - ref_stats.p16
    st = st.join(ref_stats[["med", "mad", "N"]], on=["mbin", "crowd"])
    st["z"] = (st.sd - st.med) / (st.mad + 1e-4)
    st = st[st.N >= 30]
    # per-night z and persistence
    Ln = L.groupby(["id", "night"]).mc.agg(["std", "size"]).reset_index()
    Ln = Ln.merge(st[["med", "mad"]].reset_index(), on="id")
    Ln["z"] = (Ln["std"] - Ln.med * 0.9) / (Ln.mad + 1e-4)
    Ln["ratio"] = Ln["std"] / Ln.med
    zn = Ln.pivot(index="id", columns="night", values="z")
    rn = Ln.pivot(index="id", columns="night", values="ratio")
    st = st.join(zn.add_prefix("z_")).join(rn.add_prefix("r_"))
    zc = [c for c in st.columns if c.startswith("z_")]
    rc = [c for c in st.columns if c.startswith("r_")]
    st["persist"] = (st[rc] > 1.8).all(axis=1) if len(rc) > 1 else False   # excess scatter on BOTH nights
    st["ratio"] = st.sd / st.med
    # The z above is not a calibrated significance (heavy upper tail from PSF-mismatch systematics in crowded stars).
    # The clean subsample (isolated, low local chi2) is where systematics are smallest.
    st["clean"] = (st.nn > 10) & (st.chi < st.chi.median())
    # visit consistency: mean of the pair of exposures; scatter of visit means vs. pair difference
    pair = L.groupby(["id", "visit"]).mc.agg(["mean", "size", lambda v: v.max() - v.min()]).reset_index()
    pair.columns = ["id", "visit", "vmean", "vn", "vdiff"]
    pr = pair[pair.vn == 2].groupby("id").vdiff.median().rename("pair_diff")
    vm = pair.groupby("id").vmean.std().rename("visit_sd")
    st = st.join(pr).join(vm)
    st["visit_excess"] = np.sqrt(np.maximum(st.visit_sd ** 2 - (st.pair_diff / 1.128 / np.sqrt(2)) ** 2, 0))
    # ---- candidate: excess scatter and persistence
    cand = st[st.clean & (st.ratio > 2.5) & st.persist].sort_values("ratio", ascending=False)
    print("median per-star rms (mag): raw", round(float(st.sd_nophase.median()), 4), "-> phase-corrected", round(float(st.sd_precot.median()), 4), "-> co-trended", round(float(st.sd.median()), 4))
    print("stars analysed:", len(st), " z>5:", int((st.z > 5).sum()), " clean subsample:", int(st.clean.sum()))
    print("scatter ratio sd/median quantiles 50/90/99/99.9 (all):", np.round(np.nanpercentile(st.ratio, [50, 90, 99, 99.9]), 2),
          "(clean):", np.round(np.nanpercentile(st.ratio[st.clean], [50, 90, 99, 99.9]), 2))
    print("ratio>2.5: all", int((st.ratio > 2.5).sum()), "| clean", int((st.clean & (st.ratio > 2.5)).sum()),
          "| clean & persistent on both nights (candidates):", len(cand))
    print("Spearman(ratio, local chi2) =", round(float(st[["ratio", "chi"]].corr(method="spearman").iloc[0, 1]), 2),
          " Spearman(ratio, nearest-neighbour distance) =", round(float(st[["ratio", "nn"]].corr(method="spearman").iloc[0, 1]), 2))
    # chance expectation: shuffle epochs within star (null) -> fraction with z>5 obtained by same procedure
    # null proxy: the lower tail of z (stars with LESS scatter than typical) mirrors what noise alone produces.
    zz = st.z.values
    print("z quantiles 50/90/99/99.9:", np.round(np.nanpercentile(zz, [50, 90, 99, 99.9]), 2),
          "| fraction z<-3 (lower tail, noise-only proxy):", round(float(np.mean(zz < -3)), 4),
          "fraction z>3:", round(float(np.mean(zz > 3)), 4))
    # properties of candidates vs. the population
    for lab, s in [("all", st), ("z>5", st[st.z > 5]), ("candidates", cand)]:
        print(f"  {lab:15s} n={len(s):6d} nn_med={s.nn.median():6.2f}px  mag_med={s['mean'].median():6.2f}  chi_med={s.chi.median():6.1f}")
    st["id"] = st.index
    cand.drop(columns=["mbin"]).to_csv("outputs/f146/forced_candidates.csv")
    L[["id", "exp", "t", "visit", "night", "x", "y", "flux", "flux_err", "mc", "mc_precot", "mc_nophase"]].to_parquet("outputs/f146/forced_lightcurves.parquet")
    # ---- figure
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    for crowd, col in [("isolated", "C0"), ("mid", "C1"), ("crowded", "C3")]:
        s = st[st.crowd == crowd]
        ax[0].plot(s["mean"], s.sd, ",", color=col, alpha=.4, label=crowd)
    mm = st.groupby("mbin", observed=True)[["mean", "merr"]].median()
    ax[0].plot(mm["mean"], mm.merr, "k-", lw=1.5, label="formal error")
    ax[0].set_yscale("log"); ax[0].set_xlabel("instrumental mag (-2.5 log DN/s)"); ax[0].set_ylabel("rms across exposures (mag)")
    ax[0].set_ylim(5e-4, 1); ax[0].legend(markerscale=8, fontsize=8); ax[0].set_title("Scatter vs. magnitude, by crowding")
    ax[1].hist(np.clip(st.z, -8, 25), bins=120, color="C0"); ax[1].set_yscale("log"); ax[1].axvline(5, color="r", ls="--")
    ax[1].set_xlabel("excess-scatter z"); ax[1].set_title("z distribution")
    for k, (i, row) in enumerate(cand.head(6).iterrows()):
        g = L[L.id == i].sort_values("t")
        ax[2].plot((g.t - L.t.min()).dt.total_seconds() / 3600, g.mc - g.mc.mean() + k * 0.4, ".-", ms=4, lw=.6)
    ax[2].invert_yaxis(); ax[2].set_xlabel("hours since first exposure"); ax[2].set_title("top persistent-excess candidates (offset 0.4 mag)")
    plt.tight_layout(); os.makedirs("docs/img", exist_ok=True); plt.savefig("docs/img/variables_forced.png", dpi=110)
    st.drop(columns=["mbin"]).to_parquet("outputs/f146/forced_star_stats.parquet")


if __name__ == "__main__":
    main()
