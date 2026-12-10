"""LMC F146 time series (MAST program 1018, CAR 166 Crowded Field Time Series; 216 visits in ~7 h, skycell 082m68x58y30), from the
per-visit L4 catalogs (psf_flux). Ground truth: SIMBAD variables (OGLE-type classes) in the field.
Steps: match visits by position -> instrumental magnitudes -> per-visit ensemble zero point + 2nd-order spatial polynomial ->
per-star noise from point-to-point scatter -> smooth-variability statistic V = std(9-visit bins) / expected noise of those bins.
Outputs: outputs/lmc/ts_stats.parquet, outputs/lmc/variables.csv, outputs/lmc/ts_summary.txt, docs/img/lmc_timeseries.png"""
import glob, os, re, numpy as np, pandas as pd
from scipy.spatial import cKDTree
os.makedirs("outputs/lmc", exist_ok=True)
files = sorted(glob.glob("data/lmc_ts/**/*_cat.parquet", recursive=True))
cols = ["ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "kron_abmag", "kron_abmag_err", "is_extended", "nn_distance"]
V = []
for f in files:
    d = pd.read_parquet(f, columns=cols); d = d[np.isfinite(d.ra_psf) & np.isfinite(d.dec_psf) & np.isfinite(d.psf_flux)].reset_index(drop=True); d["visit"] = int(re.search(r"_v\d+(\d{3})_", f).group(1)); V.append(d)
nvis = len(files); out = []; P = out.append
P(f"{nvis} visit catalogs, {sum(len(v) for v in V)} rows")
ra0, de0 = V[0].ra_psf.median(), V[0].dec_psf.median()
xy = lambda d: np.c_[(d.ra_psf - ra0) * np.cos(np.deg2rad(de0)) * 3600, (d.dec_psf - de0) * 3600]
# master list: union of the 8 richest visits
order = np.argsort([-len(v) for v in V])[:8]
M = xy(V[order[0]])
for k in order[1:]:
    X = xy(V[k]); dd = cKDTree(M).query(X)[0]; M = np.vstack([M, X[dd > 0.2]])
tr = cKDTree(M); n = len(M)
Fl = np.full((n, nvis), np.nan); Er = np.full((n, nvis), np.nan); Km = np.full((n, nvis), np.nan); Ke = np.full((n, nvis), np.nan)
for j, v in enumerate(V):
    dd, ii = tr.query(xy(v)); ok = dd < 0.15
    Fl[ii[ok], j] = v.psf_flux.values[ok]; Er[ii[ok], j] = v.psf_flux_err.values[ok]; Km[ii[ok], j] = v.kron_abmag.values[ok]; Ke[ii[ok], j] = v.kron_abmag_err.values[ok]
good = (np.isfinite(Fl) & (Fl > 0)).sum(1) >= 0.8 * nvis
Fl, Er, Km, Ke, M = Fl[good], Er[good], Km[good], Ke[good], M[good]; n = len(M)
P(f"master stars with >=80% detections: {n}")
# The L4 psf_flux of a single visit scatters ~10% between visits for the same star (catalog error 0.3%), twice the Kron magnitude: use Kron.
psf_mag = -2.5 * np.log10(np.where(Fl > 0, Fl, np.nan)); psf_rms = np.nanstd(psf_mag - np.nanmedian(psf_mag, 1)[:, None], 1)
mag = Km.copy(); merr = Ke.copy()
m0 = np.nanmedian(mag, 1)
# per-visit zero point: iterate median over bright, low-scatter stars + 2nd-order polynomial in (x,y)
res = mag - m0[:, None]; xs = (M[:, 0] - M[:, 0].mean()) / 100; ys = (M[:, 1] - M[:, 1].mean()) / 100
B = np.c_[np.ones(n), xs, ys, xs * ys, xs ** 2, ys ** 2]
use = (m0 < 20.0)
for _ in range(3):
    sc = 1.4826 * np.nanmedian(abs(res - np.nanmedian(res, 0)), 0)
    for j in range(nvis):
        ok = use & np.isfinite(res[:, j]) & (abs(res[:, j] - np.nanmedian(res[use, j])) < 3 * 1.4826 * np.nanmedian(abs(res[use, j] - np.nanmedian(res[use, j]))) + 1e-3)
        c = np.linalg.lstsq(B[ok], res[ok, j], rcond=None)[0]; res[:, j] -= B @ c
m1 = np.nanmedian(res, 1); res -= m1[:, None]
raw = np.nanstd(mag - m0[:, None], 1)
sig = 1.4826 * np.nanmedian(abs(res - np.nanmedian(res, 1)[:, None]), 1)
P(f"psf_flux photometry: median rms {np.nanmedian(psf_rms)*1000:.0f} mmag (Kron raw: {np.nanmedian(raw)*1000:.0f})")
P(f"ensemble correction: median rms {np.nanmedian(raw)*1000:.0f} -> {np.nanmedian(sig)*1000:.0f} mmag")
# time axis: visits are ~2 min apart; use the visit number as time (regular cadence)
t = np.arange(nvis)
pp = 1.4826 * np.nanmedian(abs(np.diff(res, axis=1)), 1) / np.sqrt(2)       # point-to-point noise (insensitive to slow variability)
BN = 9; nb = nvis // BN
bins = np.nanmean(res[:, :nb * BN].reshape(n, nb, BN), axis=2)
Vst = np.nanstd(bins, 1) / (pp / np.sqrt(BN))
# smooth amplitude: peak-to-peak of the binned light curve
amp = np.nanmax(bins, 1) - np.nanmin(bins, 1)
lag1 = np.array([np.corrcoef(r[np.isfinite(r)][:-1], r[np.isfinite(r)][1:])[0, 1] if np.isfinite(r).sum() > 50 else np.nan for r in res])
st = pd.DataFrame(dict(x=M[:, 0], y=M[:, 1], ra=ra0 + M[:, 0] / 3600 / np.cos(np.deg2rad(de0)), dec=de0 + M[:, 1] / 3600, mag=m0, rms=sig, pp=pp, V=Vst, amp_mmag=amp * 1000, lag1=lag1,
                       merr=np.nanmedian(merr, 1)))
# ---- SIMBAD ground truth
S = pd.read_csv("data/simbad/simbad_lmc.csv").drop_duplicates("oid")
cs = SkyCoordTree = cKDTree(np.c_[(S.ra - ra0) * np.cos(np.deg2rad(de0)) * 3600, (S.dec - de0) * 3600])
dd, ii = cs.query(M); ok = dd < 0.4
st["otype"] = np.where(ok, S.otype.values[ii], ""); st["simbad"] = np.where(ok, S.main_id.values[ii], "")
st.to_parquet("outputs/lmc/ts_stats.parquet")
VAR = {"RR*": "RR Lyrae", "EB*": "eclipsing binary", "cC*": "Cepheid", "Ce*": "Cepheid", "dS*": "delta Scuti", "Mi*": "Mira", "LP*": "long-period var.", "Pu*": "pulsating", "V*": "variable"}
st["cls"] = st.otype.map(VAR).fillna(pd.Series(np.where(st.otype == "", "no SIMBAD match", "other SIMBAD"), index=st.index))
st["bright"] = st.mag < 20.0
P("\nPer-star noise vs magnitude (ensemble-corrected rms, mmag; point-to-point noise; median catalog error):")
for lo, hi in [(15, 17), (17, 18), (18, 19), (19, 20), (20, 21), (21, 22)]:
    s = st[(st.mag >= lo) & (st.mag < hi)]
    if len(s) > 5: P(f"  {lo}-{hi}: n={len(s)}  rms {np.median(s.rms)*1000:.0f}  p2p {np.median(s.pp)*1000:.0f}  catalog err {np.median(s.merr)*1000:.0f}")
thr = 4.0
P(f"\nSmooth-variability statistic V (1 = pure noise); fraction of stars with V>{thr} and amp>3x p2p/sqrt(9), by SIMBAD class (stars with F146<20):")
rows = []
for c, s in st[st.bright].groupby("cls"):
    flag = (s.V > thr) & (s.amp_mmag > 3 * s.pp * 1000 / 3)
    rows.append((c, len(s), flag.mean() * 100, s.V.median()))
T = pd.DataFrame(rows, columns=["class", "n", "pct_flagged", "median_V"]).sort_values("n", ascending=False); P(T.round(1).to_string(index=False))
# lag-1 sanity: flagged stars should have positively autocorrelated residuals
fl = st.bright & (st.V > thr) & (st.amp_mmag > st.pp * 1000)
P(f"\nlag-1 autocorrelation: flagged median {st.lag1[fl].median():.2f} (n={fl.sum()}); unflagged median {st.lag1[st.bright & ~fl].median():.2f}")
# false positive proxy: stars with no SIMBAD match and non-variable SIMBAD classes
nv = st[st.bright & st.cls.isin(["no SIMBAD match", "other SIMBAD"])]
P(f"flagged among unmatched/other bright stars: {((nv.V>thr)&(nv.amp_mmag>3*nv.pp*1000/3)).mean()*100:.1f}% (n={len(nv)}); unknown variables in this group are expected")
# ---- injection-recovery on the real (ensemble-corrected) light curves: sinusoids of known amplitude/period added to every star
RNG = np.random.default_rng(5); hrs = t * 1.92 / 60; magb = [(15, 18), (18, 19), (19, 20), (20, 21), (21, 22)]
def flagged(R):
    bn = np.nanmean(R[:, :nb * BN].reshape(len(R), nb, BN), axis=2); ppx = 1.4826 * np.nanmedian(abs(np.diff(R, axis=1)), 1) / np.sqrt(2)
    return (np.nanstd(bn, 1) / (ppx / np.sqrt(BN)) > thr) & ((np.nanmax(bn, 1) - np.nanmin(bn, 1)) * 1000 > ppx * 1000)
rec = []
P("Injection-recovery: recall of sinusoidal variables (peak-to-peak amplitude in mmag) by F146 magnitude; detection = V>4 and amplitude>1x p2p noise")
for per in (3.0, 14.0):
    tab = {}
    for A in (50, 100, 200, 400, 800):
        ph = RNG.uniform(0, 2 * np.pi, (n, 1)); R = res + (A / 2000.0) * np.sin(2 * np.pi * hrs[None, :] / per + ph)
        bn = np.nanmean(R[:, :nb * BN].reshape(n, nb, BN), axis=2); ppx = 1.4826 * np.nanmedian(abs(np.diff(R, axis=1)), 1) / np.sqrt(2)
        fl_ = (np.nanstd(bn, 1) / (ppx / np.sqrt(BN)) > thr) & ((np.nanmax(bn, 1) - np.nanmin(bn, 1)) * 1000 > ppx * 1000)
        tab[A] = [fl_[(st.mag >= lo) & (st.mag < hi)].mean() * 100 for lo, hi in magb]
    T2 = pd.DataFrame(tab, index=[f"F146 {lo}-{hi}" for lo, hi in magb]).T; T2.index.name = f"P={per:g} h, amp (mmag)"; P(T2.round(0).astype(int).to_string())
    rec.append((per, T2))
nul = flagged(res)
P(f"no injection: {nul.mean()*100:.1f}% of all stars and {nul[st.bright.values].mean()*100:.1f}% of bright (F146<20) stars flagged (true variables and systematics)")
# ---- candidates for the locator
cand = st[st.bright & (st.V > thr) & (st.amp_mmag > 3 * st.pp * 1000 / 3)].sort_values("V", ascending=False).reset_index(drop=True)
# a common shape among the strongest candidates (all fade by >1 mag in the last hours) = instrumental, not stellar
jj = [int(np.argmin((st.ra - r.ra) ** 2 + (st.dec - r.dec) ** 2)) for _, r in cand.iterrows()]
cb = bins[jj]; ref = np.nanmedian(cb[cand.amp_mmag.values > 1000], axis=0)
def _corr(c):
    ok = np.isfinite(c) & np.isfinite(ref)
    return np.corrcoef(c[ok], ref[ok])[0, 1] if ok.sum() >= 15 else np.nan
cand["corr_common"] = [_corr(c) for c in cb]
cand["lost_at_end"] = [bool(np.isnan(r[-20:]).mean() > 0.3) for r in res[jj]]
cand["instrumental"] = (cand.corr_common > 0.8) | cand.lost_at_end
P(f"candidates sharing the same light-curve shape (corr>0.8 with the median of the >1 mag ones): {int(cand.instrumental.sum())} of {len(cand)} -> instrumental")
cand = pd.concat([cand[~cand.instrumental], cand[cand.instrumental]]).reset_index(drop=True)
cand["rank"] = np.arange(1, len(cand) + 1); cand["kind"] = np.where(cand.instrumental, "instrumental (common fade)", np.where(cand.cls.isin(["no SIMBAD match", "other SIMBAD"]), "unclassified candidate", cand.cls)); cand["score"] = cand.V
cand[["rank", "ra", "dec", "kind", "score", "amp_mmag", "mag", "simbad", "otype", "lag1", "corr_common"]].to_csv("outputs/lmc/variables.csv", index=False)
P(f"\ncandidates: {len(cand)}; of them classified by SIMBAD: {(~cand.kind.isin(['unclassified candidate', 'instrumental (common fade)'])).sum()}; unclassified: {(cand.kind == 'unclassified candidate').sum()}")
open("outputs/lmc/ts_summary.txt", "w", encoding="utf8").write("\n".join(out)); print("\n".join(out))
# ---- figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig = plt.figure(figsize=(15, 8.6)); gs = fig.add_gridspec(2, 4)
a = fig.add_subplot(gs[0, :2]); a.scatter(st.mag, st.rms * 1000, s=2, c="0.7", label="all stars"); a.scatter(st.mag[fl], st.rms[fl] * 1000, s=6, c="C3", label="flagged variable")
mm = np.linspace(15, 22, 50); a.plot(mm, np.interp(mm, st.sort_values("mag").mag, st.sort_values("mag").merr.rolling(60, min_periods=5).median().bfill().values) * 1000, "k-", label="catalog error"); a.set_yscale("log"); a.set_xlabel("F146 (AB)"); a.set_ylabel("rms (mmag)"); a.legend(); a.set_title("Photometric repeatability over 216 visits (7 h)")
b = fig.add_subplot(gs[0, 2:])
for (per, T2), ls in zip(rec, ["--", "-"]):
    for k, col in zip(T2.columns, ["C0", "C1", "C2", "C3", "C4"]):
        b.plot(T2.index, T2[k], ls, c=col, marker="o", label=f"{k}, P={per:g} h" if per == 14.0 else None)
b.set_xlabel("peak-to-peak amplitude (mmag)"); b.set_ylabel("recall (%)"); b.set_xscale("log"); b.set_ylim(0, 102); b.grid(alpha=.3)
b.set_title("Injected sinusoids (solid: 14 h, dashed: 3 h), by F146 magnitude"); b.legend(fontsize=7, title="mag range")
ex = []
for c in ["unclassified candidate", "instrumental (common fade)", "RR Lyrae", "eclipsing binary"]:
    s = cand[cand.kind == c].head(2); ex += list(s.index)
for k, i in enumerate(ex[:8]):
    ax = fig.add_subplot(gs[1, k % 4]) if k < 4 else None
    if ax is None: break
    r = cand.iloc[i]; j = np.argmin((st.ra - r.ra) ** 2 + (st.dec - r.dec) ** 2); ax.plot(t * 1.92 / 60, res[j] * 1000, ".", ms=3, c="0.6"); ax.plot((np.arange(nb) * BN + BN / 2) * 1.92 / 60, bins[j] * 1000, "o-", c="C3", ms=3)
    ax.invert_yaxis(); ax.set_title(f"#{int(r['rank'])} {r.kind}\nF146={r.mag:.2f} V={r.V:.0f}", fontsize=8); ax.set_xlabel("hours"); ax.set_ylabel("Δ mmag") if k == 0 else None
fig.tight_layout(); fig.savefig("docs/img/lmc_timeseries.png", dpi=105)
