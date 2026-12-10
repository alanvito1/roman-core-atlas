"""Control field: LMC (MAST program 1006, one L4 visit per skycell and filter). Same checks as for the Galactic Center, where the
truth is known (Gaia, red-clump physics), to separate field effects from method effects.
  1. astrometry vs Gaia DR3 (proper motions propagated to the Roman epoch)
  2. photometry: red-clump magnitude vs the expected LMC value; saturation knee (Roman F087 vs Gaia G)
  3. colours: red giant branch / red clump sequence in several filters
Outputs: outputs/lmc/*.csv, outputs/lmc/summary.txt, docs/img/lmc_validation.png"""
import glob, re, numpy as np, pandas as pd, os
from astropy.coordinates import SkyCoord
import astropy.units as u
os.makedirs("outputs/lmc", exist_ok=True)
EPOCH = 2026.85   # Nov 2026
rows = []
for f in sorted(glob.glob("data/lmc/**/*_cat.parquet", recursive=True)):
    m = re.search(r"_(\d+m\d+x\d+y\d+)_(f\d+)_cat", f)
    d = pd.read_parquet(f, columns=["label", "ra_psf", "dec_psf", "ra", "dec", "kron_abmag", "kron_abmag_err", "psf_flux", "psf_flux_err", "det_significance",
                                    "sharpness", "is_extended", "nn_distance", "warning_flags"])
    d["sky"], d["flt"] = m.group(1), m.group(2); rows.append(d)
C = pd.concat(rows, ignore_index=True)
C["ra_p"] = C.ra_psf.fillna(C.ra); C["dec_p"] = C.dec_psf.fillna(C.dec)
out = []; P = out.append
P(f"Roman LMC catalogs: {len(C)} rows, {C.sky.nunique()} skycells, filters {sorted(C.flt.unique())}")
G = pd.read_csv("data/gaia/gaia_dr3_lmc.csv")
G = G[G.phot_g_mean_mag.notna()].copy()
dt = EPOCH - 2016.0
G["ra26"] = G.ra + (G.pmra.fillna(0) * dt / 3.6e6) / np.cos(np.deg2rad(G.dec)); G["de26"] = G.dec + G.pmdec.fillna(0) * dt / 3.6e6
cg = SkyCoord(G.ra26.values * u.deg, G.de26.values * u.deg)
# ---- 1. astrometry, per filter
P("\n1. Astrometry vs Gaia (G<18.5, 0.3\" match, PM propagated):")
ast = []
for flt, d in C.groupby("flt"):
    d = d[(d.det_significance > 20) & (~d.is_extended.astype(bool))]
    cr = SkyCoord(d.ra_p.values * u.deg, d.dec_p.values * u.deg)
    idx, sep, _ = cg.match_to_catalog_sky(cr)
    ok = (sep.arcsec < 0.3) & (G.phot_g_mean_mag.values < 18.5)
    dra = ((d.ra_p.values[idx[ok]] - G.ra26.values[ok]) * np.cos(np.deg2rad(G.dec.values[ok])) * 3.6e6); dde = (d.dec_p.values[idx[ok]] - G.de26.values[ok]) * 3.6e6
    mad = lambda x: 1.4826 * np.median(abs(x - np.median(x)))
    ast.append(dict(filter=flt, n=int(ok.sum()), dra_mas=np.median(dra), ddec_mas=np.median(dde), rms_ra=mad(dra), rms_dec=mad(dde)))
ast = pd.DataFrame(ast); ast.to_csv("outputs/lmc/astrometry.csv", index=False); P(ast.round(1).to_string(index=False))
# ---- build a multi-band table: master = F158 detections, match others within 0.15"
base = C[C.flt == "f158"].reset_index(drop=True)
bc = SkyCoord(base.ra_p.values * u.deg, base.dec_p.values * u.deg)
for flt in sorted(C.flt.unique()):
    if flt == "f158":
        base["m_f158"] = base.kron_abmag; continue
    d = C[C.flt == flt].reset_index(drop=True)
    idx, sep, _ = bc.match_to_catalog_sky(SkyCoord(d.ra_p.values * u.deg, d.dec_p.values * u.deg))
    ok = sep.arcsec < 0.15
    base[f"m_{flt}"] = np.where(ok, d.kron_abmag.values[idx], np.nan)
idx, sep, _ = bc.match_to_catalog_sky(cg.__class__(G.ra26.values * u.deg, G.de26.values * u.deg)) if False else (None, None, None)
ig, sg, _ = cg.match_to_catalog_sky(bc)
base["G"] = np.nan; base["bp_rp"] = np.nan
ok = sg.arcsec < 0.3
base.loc[ig[ok], "G"] = G.phot_g_mean_mag.values[ok]
if "bp_rp" in G: base.loc[ig[ok], "bp_rp"] = G.bp_rp.values[ok]
base.to_parquet("outputs/lmc/multiband.parquet")
P(f"\nF158 master: {len(base)} sources; with Gaia: {int(base.G.notna().sum())}")
for flt in ["f062", "f087", "f106", "f129", "f184", "f213", "f146"]:
    if f"m_{flt}" in base: P(f"  detected also in {flt}: {base['m_'+flt].notna().mean()*100:.1f}%")
# ---- 2a. red clump in several filters (LMC RC: K_s ~ 17.0 Vega -> ~18.85 AB; expect similar in F213, brighter reddening-free colour sequences)
P("\n2. Red clump (peak of the luminosity function between AB 17.5 and 20)")
def rc_peak(mag, lo, hi):
    h, e = np.histogram(mag[(mag > lo) & (mag < hi)], bins=np.arange(lo, hi, 0.04)); k = np.convolve(h, np.ones(5) / 5, "same").argmax()
    return 0.5 * (e[k] + e[k + 1]), h
# Expected (LMC red clump, 2MASS Vega): H = 17.03 (Laney+2012, from Koerwer 2009) -> AB 18.42 (H_AB-H_Vega = 1.39);
# K_s = 16.89 dereddened (Alves+2007) -> ~16.92 observed -> AB 18.77 (K_AB-K_Vega = 1.85). F184 lies between H and K_s.
# Only the NIR filters are used: in the optical the clump is not isolated by the magnitude window used here.
exp = {"f158": 18.42, "f184": 18.6, "f213": 18.77}
for flt in ["f158", "f184", "f213"]:
    mm = base[f"m_{flt}"].dropna().values; pk, _ = rc_peak(mm, 17.5, 20.0)
    P(f"  {flt}: RC peak AB = {pk:.2f}  expected ~{exp[flt]:.2f}  difference {pk-exp[flt]:+.2f}  (n={len(mm)})")
# ---- 2b. saturation knee: Roman F087 AB vs Gaia G
P("\n3. Brightness limit / saturation: median (F087_AB - G) in G bins (flat = linear; departures at the bright end = saturation)")
g = base.dropna(subset=["G", "m_f087"]).copy(); g["d"] = g.m_f087 - g.G
gb = g.groupby(pd.cut(g.G, [11, 13, 14, 15, 16, 17, 18, 19]), observed=True).agg(n=("d", "size"), med=("d", "median"), mad=("d", lambda x: 1.4826 * np.median(abs(x - np.median(x))))).round(2)
P(gb.to_string()); gb.to_csv("outputs/lmc/saturation_knee.csv")
P(f"  brightest Roman entries (AB): F158 {base.m_f158.min():.2f}  F213 {base.m_f213.min():.2f}  F087 {base.m_f087.min():.2f}")
open("outputs/lmc/summary.txt", "w", encoding="utf8").write("\n".join(out)); print("\n".join(out))
# ---- figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
s = base.dropna(subset=["m_f062", "m_f213"]) if "m_f213" in base else base
cmd = base.dropna(subset=["m_f129", "m_f184"]).sample(min(60000, base.m_f129.notna().sum()), random_state=1)
ax[0].hist2d(cmd.m_f129 - cmd.m_f184, cmd.m_f184, bins=[120, 160], range=[[-0.2, 1.2], [14, 22]], cmap="magma", norm=matplotlib.colors.LogNorm())
ax[0].invert_yaxis(); ax[0].set_xlabel("F129−F184"); ax[0].set_ylabel("F184 (AB)"); ax[0].set_title("LMC colour–magnitude diagram (red clump, RGB)")
ax[1].errorbar(gb.index.map(lambda i: i.mid), gb.med, gb.mad, fmt="o-"); ax[1].axhline(gb.med.iloc[-2], c="gray", ls=":"); ax[1].set_xlabel("Gaia G"); ax[1].set_ylabel("F087(AB) − G"); ax[1].set_title("Saturation check (flat = linear)")
ax[2].bar(ast["filter"], ast.rms_ra, label="RA"); ax[2].bar(ast["filter"], ast.rms_dec, alpha=.5, label="Dec"); ax[2].set_ylabel("robust scatter vs Gaia (mas)"); ax[2].legend(); ax[2].set_title("Astrometry vs Gaia")
fig.tight_layout(); fig.savefig("docs/img/lmc_validation.png", dpi=105)
