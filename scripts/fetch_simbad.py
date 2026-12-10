"""Fetch every SIMBAD object in the Roman patch (CfA mirror; the CDS host returns 404 here).
Output: data/simbad/simbad_patch.csv (gitignored)."""
import io, sys, requests, pandas as pd
URL = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
import argparse
ap = argparse.ArgumentParser(); ap.add_argument("--ra", type=float, default=266.41683); ap.add_argument("--dec", type=float, default=-29.00781)
ap.add_argument("--radius", type=float, default=0.135); ap.add_argument("out", nargs="?", default="data/simbad/simbad_patch.csv")
a = ap.parse_args(); RA0, DEC0, R = a.ra, a.dec, a.radius   # default: Sgr A*, covers the 4-skycell patch
Q = f"""SELECT b.oid, b.main_id, b.ra, b.dec, b.otype, b.sp_type, b.pmra, b.pmdec, b.plx_value,
 b.nbref, f.J, f.H, f.K, f.V
FROM basic AS b LEFT JOIN allfluxes AS f ON f.oidref=b.oid
WHERE CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{RA0},{DEC0},{R}))=1"""
r = requests.post(URL, data={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":Q}, timeout=300)
r.raise_for_status()
d = pd.read_csv(io.StringIO(r.text))
d.to_csv(a.out, index=False)
print(len(d), "objects"); print(d.otype.value_counts().head(25).to_string())
