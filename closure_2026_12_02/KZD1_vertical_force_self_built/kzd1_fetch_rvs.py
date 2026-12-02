#!/usr/bin/env python3
"""D8: after the main DR4 chunks, fetch rv_chisq_pvalue and rv_nb_stat_transits_robust from gaiadr4.all_source_rvs for
every row with a radial velocity, by uploading their source_ids (batches of 50,000, one async job at a time).
  python3 -B kzd1_fetch_rvs.py --data DIR        (run through kzd1_fetch_login.sh's environment for the login)"""
import argparse, glob, os, time, hashlib
import pandas as pd
from astropy.table import Table
ap = argparse.ArgumentParser(); ap.add_argument("--data", required=True); a = ap.parse_args()
from astroquery.gaia import Gaia
import kzd1_fetch as F
Gaia.ROW_LIMIT = -1
ids = pd.concat([pd.read_csv(f, usecols=["source_id", "radial_velocity"]) for f in sorted(glob.glob(os.path.join(a.data, "kzd1_dr4_chunk*.csv")))])
ids = ids.loc[ids["radial_velocity"].notna(), "source_id"].astype("int64").unique()
out, parts = os.path.join(a.data, "kzd1_dr4_rvs.csv"), []
for k in range(0, len(ids), 50_000):
    pf = os.path.join(a.data, f"kzd1_dr4_rvs_part{k // 50_000:03d}.csv")
    if not os.path.exists(pf):
        vot = os.path.join(a.data, "ids_upload.xml"); Table({"source_id": ids[k:k + 50_000]}).write(vot, format="votable", overwrite=True)
        for wait in (600, 1200, 1800, None):
            try:
                t = Gaia.launch_job_async(F.RVS_UP, upload_resource=vot, upload_table_name="ids").get_results()
                t.to_pandas().to_csv(pf + ".part", index=False); os.replace(pf + ".part", pf); break
            except Exception as e:
                print(time.strftime("%H:%M:%SZ", time.gmtime()), "rvs part", k // 50_000, "FAILED", type(e).__name__, str(e)[:200], flush=True)
                if wait is None: raise
                time.sleep(wait)
    parts.append(pf); print("rvs part", k // 50_000, "ok", flush=True)
pd.concat([pd.read_csv(p) for p in parts]).to_csv(out, index=False)
print("rows", sum(1 for _ in open(out)) - 1, "sha256", hashlib.sha256(open(out, "rb").read()).hexdigest())
