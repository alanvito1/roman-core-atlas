"""Colours of the SIMBAD-named objects in the Roman patch, relative to their local surroundings (reddening-independent excess).
Reads outputs/crossmatch/simbad_matches.csv (from crossmatch_simbad.py). Writes outputs/crossmatch/simbad_colors.csv and docs/img/simbad_colors.png."""
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
cat = pd.read_parquet("outputs/catalog/release/gc_roman_v1.parquet")
s = pd.read_csv("outputs/crossmatch/simbad_matches.csv")
ok = cat.col_f158_f213.notna() & (cat.quality == 0) if "quality" in cat else cat.col_f158_f213.notna()
cc = cat[ok].reset_index(drop=True)
xy = np.c_[(cc.ra - 266.41683) * np.cos(np.deg2rad(-29.0078)) * 3600, (cc.dec + 29.00781) * 3600]
tr = cKDTree(xy)
m = s[(s.sep_arcsec < 0.2) & s.r_col_f158_f213.notna()].copy()
m = m.merge(cat[["id", "ra", "dec"]].rename(columns={"id": "roman_id", "ra": "rra", "dec": "rdec"}), on="roman_id")
mxy = np.c_[(m.rra - 266.41683) * np.cos(np.deg2rad(-29.0078)) * 3600, (m.rdec + 29.00781) * 3600]
loc = tr.query_ball_point(mxy, 15.0)
m["col_local"] = [np.median(cc.col_f158_f213.values[i]) if len(i) > 20 else np.nan for i in loc]
m["excess"] = m.r_col_f158_f213 - m.col_local
m["dist_sgra"] = np.hypot(mxy[:, 0], mxy[:, 1])
def cls(o):
    return {"*": "star", "LP*": "long-period var.", "Mi*": "Mira", "OH*": "OH/IR star", "WR*": "Wolf-Rayet/Ofpe", "IR": "IR source", "X": "X-ray", "V*": "variable"}.get(o, None)
m["cls"] = m.otype.map(cls)
g = m.dropna(subset=["cls", "excess"]).groupby("cls").agg(n=("excess", "size"), colour=("r_col_f158_f213", "median"), excess=("excess", "median"),
    p16=("excess", lambda x: np.percentile(x, 16)), p84=("excess", lambda x: np.percentile(x, 84))).sort_values("excess")
print(g.round(2).to_string())
g.to_csv("outputs/crossmatch/simbad_colors.csv")
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
order = list(g.index)
ax[0].boxplot([m[m.cls == c].excess.dropna() for c in order], vert=False, tick_labels=[f"{c} (n={g.loc[c,'n']})" for c in order], showfliers=False)
ax[0].axvline(0, c="k", lw=.6); ax[0].set_xlabel("F158−F213 excess over local median (mag)"); ax[0].set_title("Colour of named classes vs their surroundings")
star = m[m.cls == "star"]
ax[1].scatter(star.dist_sgra, star.excess, s=4, alpha=.4); ax[1].set_xlabel("distance to Sgr A* (arcsec)"); ax[1].set_ylabel("F158−F213 excess"); ax[1].set_title("SIMBAD 'star' entries"); ax[1].set_ylim(-2.5, 3.5)
fig.tight_layout(); fig.savefig("docs/img/simbad_colors.png", dpi=110)
print("matched with colours:", len(m))
