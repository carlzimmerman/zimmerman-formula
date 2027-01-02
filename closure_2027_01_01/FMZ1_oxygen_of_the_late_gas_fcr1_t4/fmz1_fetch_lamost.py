"""FMZ1: every LAMOST DR10 v2.0 spectrum within 1 arcmin of each place (China-VO simple cone search, one call per galaxy).
Writes _external_data/fmz1/lamost_near.csv."""
import os, io, time, urllib.request, warnings, pandas as pd
from astropy.io.votable import parse
warnings.simplefilter("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); OUT = os.path.join(ROOT, "_external_data", "fmz1")
P = pd.read_csv(os.path.join(HERE, "fmz1_places.csv")).drop_duplicates("name"); res = []
for _, r in P.iterrows():
    u = "http://www.lamost.org/dr10/v2.0/voservice/conesearch?ra=%.6f&dec=%.6f&sr=0.016667" % (r.ra, r.dec)
    for k in range(3):
        try: t = parse(io.BytesIO(urllib.request.urlopen(u, timeout=90).read())).get_first_table().to_table(use_names_over_ids=True).to_pandas(); break
        except Exception as e: print("retry", r["name"], e); time.sleep(5); t = pd.DataFrame()
    if len(t):
        keep = [c for c in ("obsid", "designation", "obsdate", "ra", "dec", "class", "subclass", "z", "z_err", "snrg", "snrr", "snri") if c in t.columns]
        t = t[keep].copy(); t.insert(0, "name", r["name"]); res.append(t)
    print(r["name"], len(t), flush=True)
R = pd.concat(res) if res else pd.DataFrame(); R.to_csv(os.path.join(OUT, "lamost_near.csv"), index=False); print("rows", len(R))
