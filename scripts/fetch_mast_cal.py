"""Downloads L2 (*_cal.asdf + *_cat.parquet per exposure) of program 1054, F146, for forced photometry.
Usage: python scripts/fetch_mast_cal.py --regex "r0105402002001002(06|12)_000[12]_" --detector WFI13 [--dest data/mast_l2]
Each cal.asdf is ~220-314 MB; only what is requested is downloaded.
"""
import argparse, socket, time
socket.setdefaulttimeout(120)   # requests with no timeout hangs forever when MAST stops answering
from astroquery.mast import MastMissions

p = argparse.ArgumentParser()
p.add_argument("--regex", required=True, help="regex on fileSetName, e.g. r010540200200100[23]0(06|12|18|24|30)_000[12]_")
p.add_argument("--detector", default="WFI13")
p.add_argument("--suffixes", nargs="+", default=["_cal.asdf", "_cat.parquet"])
p.add_argument("--dest", default="data/mast_l2")
a = p.parse_args()
m = MastMissions(mission="roman")
r = m.query_region("17h45m40.04s -29d00m28.1s", radius=3.0, limit=10000)
df = r.to_pandas()
ok = (df.dataset_category == "detector") & (df.optical_element == "F146") & (df.detector == a.detector)
ok &= df.fileSetName.str.contains(a.regex)
prods = m.get_product_list(r[list(df.index[ok])])
sel = prods[[k for k in range(len(prods)) if str(prods["filename"][k]).endswith(tuple(a.suffixes))
             and "_wfi" in str(prods["filename"][k]) and "_f146_" in str(prods["filename"][k])]]
print(len(sel), "arquivos,", round(sum(sel["size"]) / 1e6), "MB", flush=True)
import os
for k in range(len(sel)):
    fn = str(sel["filename"][k]); fs = fn.rsplit("_", 2)[0] if False else fn[: fn.index("_f146") + 5]
    dest = os.path.join(a.dest, "mastDownload", "roman", fs, fn)
    for tent in range(6):
        if os.path.exists(dest) and os.path.getsize(dest) == int(sel["size"][k]):
            break
        try:
            if os.path.exists(dest):
                os.remove(dest)
            m.download_products(sel[[k]], download_dir=a.dest)
        except Exception as e:  # timeout / connection
            print("  failure", fn, type(e).__name__, "attempt", tent + 1, flush=True)
            time.sleep(5)
    print("ok" if os.path.exists(dest) and os.path.getsize(dest) == int(sel["size"][k]) else "FAILED", fn, flush=True)
