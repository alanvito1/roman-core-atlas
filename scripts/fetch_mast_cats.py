"""Download L4 catalogs (*_cat.parquet) and previews of program 1054 (Galactic Center) from MAST, by filter/skycell.
Skips what already exists (astroquery cache). Usage: python scripts/fetch_mast_cats.py --filters F062 F106 --skycells 267m27x51y29 ...
"""
import argparse
from astroquery.mast import MastMissions

p = argparse.ArgumentParser()
p.add_argument("--filters", nargs="+", default=["F062", "F087", "F106", "F129", "F158", "F184", "F213"])
p.add_argument("--skycell-regex", default=r"267m27x5[12]y(29|30)_")
p.add_argument("--dest", default="data/mast")
a = p.parse_args()
m = MastMissions(mission="roman")
r = m.query_region("17h45m40.04s -29d00m28.1s", radius=3.0, limit=10000)
df = r.to_pandas()
ok = (df.dataset_category == "skycell") & df.optical_element.isin(a.filters) & df.fileSetName.str.contains(a.skycell_regex)
prods = m.get_product_list(r[list(df.index[ok])])
sel = prods[[k for k in range(len(prods)) if str(prods["filename"][k]).endswith(("cat.parquet", "preview.png"))]]
print(len(sel), "files,", round(sum(sel["size"]) / 1e6), "MB", flush=True)
print(len(m.download_products(sel, download_dir=a.dest)), "ok")
