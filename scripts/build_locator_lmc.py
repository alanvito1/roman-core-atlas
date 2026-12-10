"""Builds the LMC control-field locator (locator/lmc.html), same viewer as the Galactic Center one (scripts/build_locator.py).
Source: outputs/lmc/multiband.parquet (scripts/lmc_validate.py) + Gaia DR3 (data/gaia/gaia_dr3_lmc.csv).
Layers: bright IR without Gaia, colour outliers (local z of F158-F213), and "variable candidates" from outputs/lmc/variables.csv if present
(scripts/lmc_timeseries.py). Usage: python scripts/build_locator_lmc.py"""
import json, os, re, sys
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(__file__))
from build_locator import HTML

b = pd.read_parquet("outputs/lmc/multiband.parquet").reset_index(drop=True)
G = pd.read_csv("data/gaia/gaia_dr3_lmc.csv"); G = G[G.phot_g_mean_mag.notna()].copy()
dt = 2026.85 - 2016.0
G["ra26"] = G.ra + (G.pmra.fillna(0) * dt / 3.6e6) / np.cos(np.deg2rad(G.dec)); G["de26"] = G.dec + G.pmdec.fillna(0) * dt / 3.6e6
bc = SkyCoord(b.ra_p.values * u.deg, b.dec_p.values * u.deg)
ig, sg, _ = SkyCoord(G.ra26.values * u.deg, G.de26.values * u.deg).match_to_catalog_sky(bc)
ok = sg.arcsec < 0.3
b["gid"] = ""; b.loc[ig[ok], "gid"] = G.source_id.astype("int64").astype(str).values[ok]; b.loc[ig[ok], "gG"] = G.phot_g_mean_mag.values[ok]
b["col"] = b.m_f158 - b.m_f213; b["col2"] = b.m_f129 - b.m_f184
gal = bc.galactic; b["l"] = np.where(gal.l.deg < 180, gal.l.deg, gal.l.deg - 360); b["b"] = gal.b.deg
# flags: 1 bright IR without Gaia, 2/4 colour outlier (blue/red, local z, 20" radius), 8 has Gaia
x = (b.ra_p - b.ra_p.median()) * np.cos(np.deg2rad(b.dec_p.median())) * 3600; y = (b.dec_p - b.dec_p.median()) * 3600
xy = np.c_[x, y]; tr = cKDTree(xy); cc = b.col.values; f = np.zeros(len(b), int)
nb = tr.query_ball_point(xy[np.isfinite(cc)], 20.0); ii = np.where(np.isfinite(cc))[0]
z = np.full(len(b), np.nan)
for i, n in zip(ii, nb):
    v = cc[n]; v = v[np.isfinite(v)]
    if len(v) > 30: z[i] = (cc[i] - np.median(v)) / (1.4826 * np.median(abs(v - np.median(v))) + 1e-3)
f[(b.m_f158 < 17.5) & (b.gid == "")] |= 1; f[z < -3] |= 2; f[z > 3] |= 4; f[b.gid != ""] |= 8
nz = lambda s, nd: [(-99 if pd.isna(v) else round(float(v), nd)) for v in s]
b["id"] = ["roman_lmc_f158_%06d_%s" % (l, s[-6:]) for l, s in zip(b.label, b.sky)]
data = dict(ra0=float(b.ra_p.median()), dec0=float(b.dec_p.median()), id=b.id.tolist(), ra=[round(v, 6) for v in b.ra_p], dec=[round(v, 6) for v in b.dec_p],
            l=[round(v, 5) for v in b.l], b=[round(v, 5) for v in b.b], m=nz(b.m_f158, 2), c=nz(b.col, 2), c2=nz(b.col2, 2),
            s=[round(float(v), 1) for v in b.det_significance], q=[0] * len(b), f=f.tolist(), gid=b.gid.tolist(), gG=nz(b.gG, 2))
html = HTML.replace("Roman Locator · Galactic Center", "Roman Locator · LMC control field").replace("<b>Roman · Galactic Center</b>", "<b>Roman · LMC (control)</b>")
html = html.replace("/^roman_gc/", "/^roman_lmc/").replace("roman_gc_f158_000123", "roman_lmc_f158_000123_58y30").replace("266.41 -29.00", "80.85 -69.74")
html = html.replace("F158 ≤ <input id=\"mmax\" type=\"number\" value=\"23\"", "F158 ≤ <input id=\"mmax\" type=\"number\" value=\"24\"")
vp = "outputs/lmc/variables.csv"
if os.path.exists(vp):
    v = pd.read_csv(vp).head(40)
    data["cl"] = [[round(float(r.ra), 6), round(float(r.dec), 6), 2.0, round(float(r.amp_mmag)), int(r["rank"]), str(r.kind), round(float(r.score), 1)] for _, r in v.iterrows()]
    html = html.replace("most regular clumps", "variable candidates (F146 series)").replace("jump to clump…", "jump to variable…")
    html = re.sub(r"info\.textContent=\['Clump #'.*?\]\.join\(String\.fromCharCode\(10\)\);",
                  "info.textContent=['Variable candidate #'+c[4],'class: '+c[5],'amplitude ~'+c[3]+' mmag   score '+c[6],'F146 series of 216 visits over ~7 h (program 1018);','known type = SIMBAD, else unclassified candidate'].join(String.fromCharCode(10));", html, flags=re.S)
    html = html.replace("o.textContent='#'+c[4]+' · N='+c[3]+' · '+c[5]+' · p='+c[6]", "o.textContent='#'+c[4]+' · '+c[5]+' · '+c[3]+' mmag · score '+c[6]")
else:   # keep the elements (the script references them) but hide them
    html = html.replace('<label><input type="checkbox" id="l3">', '<label style="display:none"><input type="checkbox" id="l3">').replace('<select id="cj">', '<select id="cj" style="display:none">')
os.makedirs("locator", exist_ok=True)
open("locator/lmc.html", "w", encoding="utf8").write(html.replace("__DATA__", json.dumps(data, separators=(",", ":"))))
print(f"locator/lmc.html: {os.path.getsize('locator/lmc.html')/1e6:.1f} MB, {len(b)} sources, Gaia {int((b.gid!='').sum())}, outliers {int(((f&6)>0).sum())}, variables {len(data.get('cl', []))}")
