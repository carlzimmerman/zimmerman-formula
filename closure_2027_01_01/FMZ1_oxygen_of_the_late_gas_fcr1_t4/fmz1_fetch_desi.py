"""FMZ1: every DESI DR1 redshift within 1 arcmin of each place (NOIRLab Data Lab TAP, anonymous, one small query per galaxy).
Writes _external_data/fmz1/desi_near.csv. Which of them count is decided in fmz1.py."""
import os, io, time, urllib.parse, urllib.request, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); OUT = os.path.join(ROOT, "_external_data", "fmz1")
URL = "https://datalab.noirlab.edu/tap/sync"
def q(sql):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql}).encode()
    t = urllib.request.urlopen(URL, data=data, timeout=120).read().decode()
    if t.lstrip().startswith("<"): raise RuntimeError(t[:300])
    return pd.read_csv(io.StringIO(t))
if __name__ == "__main__":
    P = pd.read_csv(os.path.join(HERE, "fmz1_places.csv")).drop_duplicates("name"); res = []
    for _, r in P.iterrows():
        sql = ("SELECT targetid,mean_fiber_ra,mean_fiber_dec,z,zerr,zwarn,spectype,program,survey,zcat_primary FROM desi_dr1.zpix "
               "WHERE 't' = q3c_radial_query(mean_fiber_ra,mean_fiber_dec,%.6f,%.6f,0.016667)" % (r.ra, r.dec))
        for k in range(3):
            try: d = q(sql); break
            except Exception as e: print("retry", r["name"], e); time.sleep(5); d = pd.DataFrame()
        if len(d): d.insert(0, "name", r["name"]); res.append(d)
        print(r["name"], len(d), flush=True)
    R = pd.concat(res); R.to_csv(os.path.join(OUT, "desi_near.csv"), index=False); print("rows", len(R))
