"""Download L4 catalogs (*_cat.parquet) of the LMC field from MAST.
Default: program 1006 (CAR-138, photometric/astrometric performance), one visit per (skycell, filter).
Time series: python scripts/fetch_lmc.py --program 1018 --sky 082m68x58y30 --filter F146 --visits 0 --dest data/lmc_ts
(program 1018 = CAR 166 Crowded Field Time Series: 216 visits in ~7 h; --visits 0 means all)."""
import argparse, os
from astroquery.mast import MastMissions
ap = argparse.ArgumentParser(); ap.add_argument("--dest", default="data/lmc"); ap.add_argument("--visits", type=int, default=1)
ap.add_argument("--program", type=int, default=1006); ap.add_argument("--sky", default=""); ap.add_argument("--filter", default="")
a = ap.parse_args()
m = MastMissions(mission="roman")
r = m.query_region("05h23m34s -69d45m22s", radius=3.0, limit=10000)
df = r.to_pandas()
df = df[(df.program == a.program) & (df.dataset_category == "skycell")].copy()
df["sky"] = df.fileSetName.str.extract(r"_(\d+[mp]\d+x\d+y\d+)_")[0]
if a.sky: df = df[df.sky == a.sky]
if a.filter: df = df[df.optical_element == a.filter]
pick = df.sort_values("fileSetName")
pick = pick.groupby(["sky", "optical_element"]).head(a.visits) if a.visits else pick
print(len(pick), "datasets", flush=True)
prods = m.get_product_list(r[[int(i) for i in pick.index]])
sel = prods[[k for k in range(len(prods)) if str(prods["filename"][k]).endswith("cat.parquet")]]
done = {os.path.basename(p) for _, _, fs in os.walk(a.dest) for p in fs}
sel = sel[[k for k in range(len(sel)) if str(sel["filename"][k]) not in done]]
print(len(sel), "catalogs to download,", round(sum(sel["size"]) / 1e6), "MB", flush=True)
os.makedirs(a.dest, exist_ok=True)
for i in range(0, len(sel), 20):               # chunks: resumable, bounded failures
    print(i, len(m.download_products(sel[i:i + 20], download_dir=a.dest)), "ok", flush=True)
print("done", flush=True)
