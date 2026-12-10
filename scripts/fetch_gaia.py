"""Download Gaia DR3 stars around the Galactic Center (cone). Output: data/gaia/gaia_dr3_gc.csv
The Gaia archive truncates queries at 50000 rows: we split recursively (dec, then RA) when the cap is hit.
Usage: python scripts/fetch_gaia.py [--radius 2.4] [--gmax 17]
"""
import argparse, os, time
import numpy as np, pandas as pd
from astroquery.gaia import Gaia

Gaia.ROW_LIMIT = -1
CAP = 50000
ap = argparse.ArgumentParser()
ap.add_argument("--ra", type=float, default=266.41683)   # 17:45:40.04
ap.add_argument("--dec", type=float, default=-29.00781)  # -29:00:28.1
ap.add_argument("--radius", type=float, default=2.4)
ap.add_argument("--gmax", type=float, default=17.0)
ap.add_argument("--out", default="data/gaia/gaia_dr3_gc.csv")
a = ap.parse_args()
os.makedirs(os.path.dirname(a.out), exist_ok=True)
dra = a.radius / np.cos(np.radians(a.dec))
parts = []


def split(dlo, dhi, rlo, rhi, depth):
    if (rhi - rlo) * np.cos(np.radians(a.dec)) >= (dhi - dlo):
        m = (rlo + rhi) / 2; query(dlo, dhi, rlo, m, depth + 1); query(dlo, dhi, m, rhi, depth + 1)
    else:
        m = (dlo + dhi) / 2; query(dlo, m, rlo, rhi, depth + 1); query(m, dhi, rlo, rhi, depth + 1)


def query(dlo, dhi, rlo, rhi, depth=0):
    """Per-region disk cache (resumable). Persistent failure => split the region in two."""
    key = f"{dlo:.4f}_{dhi:.4f}_{rlo:.4f}_{rhi:.4f}_{a.gmax}"
    cache = os.path.join(os.path.dirname(a.out), "parts", key + ".csv")
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    if os.path.exists(cache):
        parts.append(pd.read_csv(cache)); return
    q = f"""SELECT source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe
FROM gaiadr3.gaia_source
WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a.ra},{a.dec},{a.radius}))
AND dec >= {dlo} AND dec < {dhi} AND ra >= {rlo} AND ra < {rhi} AND phot_g_mean_mag < {a.gmax}"""
    t = None
    for attempt in range(3):
        try:
            t = Gaia.launch_job_async(q).get_results().to_pandas(); break
        except Exception as e:
            print("failure", attempt, str(e)[:50].replace(chr(10), " "), flush=True); time.sleep(5 * (attempt + 1))
    if t is None:
        if depth >= 8:
            raise RuntimeError("query failed even after splitting")
        print(f"splitting region after failures (depth {depth})", flush=True); split(dlo, dhi, rlo, rhi, depth); return
    if len(t) >= CAP and depth < 8:  # truncated: split
        split(dlo, dhi, rlo, rhi, depth); return
    t.to_csv(cache, index=False); parts.append(t)
    print(f"dec {dlo:.2f}..{dhi:.2f} ra {rlo:.2f}..{rhi:.2f}: {len(t)}", flush=True)


edges = np.linspace(a.dec - a.radius, a.dec + a.radius, 7)
for lo, hi in zip(edges[:-1], edges[1:]):
    query(lo, hi, a.ra - dra, a.ra + dra)
t = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
t.to_csv(a.out, index=False)
print(len(t), "sources ->", a.out, "| max per query:", max(len(p) for p in parts))
