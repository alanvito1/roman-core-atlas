"""Download L4 catalogs (*_cat.parquet) for the LMC field of program 1006 (CAR-138 photometric/astrometric performance):
one visit per (skycell, filter), the earliest by name. Usage: python scripts/fetch_lmc.py [--dest data/lmc] [--visits 1]"""
import argparse, os
from astroquery.mast import MastMissions
ap = argparse.ArgumentParser(); ap.add_argument("--dest", default="data/lmc"); ap.add_argument("--visits", type=int, default=1)
a = ap.parse_args()
m = MastMissions(mission="roman")
r = m.query_region("05h23m34s -69d45m22s", radius=3.0, limit=10000)
df = r.to_pandas()
df = df[(df.program == 1006) & (df.dataset_category == "skycell")].copy()
df["sky"] = df.fileSetName.str.extract(r"_(\d+[mp]\d+x\d+y\d+)_")[0]
pick = df.sort_values("fileSetName").groupby(["sky", "optical_element"]).head(a.visits)
print(len(pick), "datasets", flush=True)
prods = m.get_product_list(r[[int(i) for i in pick.index]])
sel = prods[[k for k in range(len(prods)) if str(prods["filename"][k]).endswith("cat.parquet")]]
print(len(sel), "catalogs,", round(sum(sel["size"]) / 1e6), "MB", flush=True)
os.makedirs(a.dest, exist_ok=True)
print(len(m.download_products(sel, download_dir=a.dest)), "ok", flush=True)
